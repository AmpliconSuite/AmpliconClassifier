"""Native BFB walk evidence: cycles_file_bfb_props() on synthetic walks.

Walk steps are classified as foldback (same chromosome, opposite orientation, ends < fb_dist_cut apart),
distal (other SV junctions), interchromosomal (also distal, and the walk can no longer support BFB) or
reference. The gate needs foldback CN weight > min_fb_break_weight, at least min_bfb_walks BFB walks and
at least min_bfb_foldbacks foldback traversals in those walks.
"""
import contextlib
import os
import unittest
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import _pathfix  # noqa: F401
import amplicon_classifier as ac
from ampclasslib.ac_util import ConfigVars
from ampclasslib.bfb_walk_evidence import (DISTAL, ENCOMPASSED, FOLDBACK, REFERENCE, SKIPPED, everted_edge_keys,
                                           label_walk_steps, normalize_walk)

# 20 kbp chr1 segments in reference order, one chr2 segment, a 500 bp chr1 segment, a 200 kbp chr1 segment and two
# contiguous 3 kbp chr1 segments (as CycleExtractor lists them; AA would merge them).
SEGS = {0: (None, 0, 0),
        1: ("chr1", 1000000, 1020000), 2: ("chr1", 1020001, 1040000),
        3: ("chr1", 1040001, 1060000), 4: ("chr1", 1060001, 1080000),
        5: ("chr2", 5000000, 5020000), 6: ("chr1", 1080001, 1080500),
        7: ("chr1", 3000000, 3200000),
        8: ("chr1", 2000000, 2003000), 9: ("chr1", 2003001, 2006000)}

FB_A = [0, 1, 2, 3, -3, -2, 0]     # one foldback (3+ -> 3-)
FB_B = [0, 2, -2, -1, 0]           # one foldback (2+ -> 2-)
FB_TWO = [0, 1, 2, 3, -3, -2, 2, 3, 0]   # two foldbacks in one walk
FB_INTERCHROM = [0, 1, 2, 3, -3, -2, 5, 0]   # foldback, then a chr1 -> chr2 junction
TANDEM_CYCLE = [1, 2, 3, 4]        # closed; 4+ -> 1- spans 80 kbp
TINY_FB = [0, 6, -6, 0]            # foldback between two < minCycleSize segments
ELIDED = [0, 2, 3, 6, -3, -2, 0]   # 500 bp excursion at the 3+ -> 3- foldback
TRIVIAL = [0, 7, 0]                # 200 kbp open walk without SVs
SPLIT_FB = [0, 8, 9, -9, -8, 0]    # foldback between two 3 kbp segments whose runs (8+9) are 6 kbp
SPLIT_REF = [0, 8, 9, 0]           # reference step between two 3 kbp segments

PLAIN_GRAPH = "discordant\tchr1:1020000+->chr1:1020001+\t3\t10\t0\n"
EVERTED_GRAPH = "discordant\tchr1:1080000+->chr1:1000000-\t3\t10\t0\n"   # joins the ends of TANDEM_CYCLE


@contextlib.contextmanager
def config(**values):
    old = {k: getattr(ConfigVars, k) for k in values}
    for k, v in values.items():
        setattr(ConfigVars, k, v)
    try:
        yield
    finally:
        for k, v in old.items():
            setattr(ConfigVars, k, v)


class BFBWalkEvidenceTests(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.old_args = getattr(ac, "args", None)
        ac.args = SimpleNamespace(ref="GRCh38")

    def tearDown(self):
        ac.args = self.old_args
        self.tmp.cleanup()

    def props(self, walks, cns, invalid=(), graph=PLAIN_GRAPH):
        graphf = os.path.join(self.tmp.name, "graph.txt")
        with open(graphf, "w") as f:
            f.write(graph)
        fb_bwp, nfb_bwp, bfb_cwp, has_ec, nonbfb_inds, bfb_inds = ac.cycles_file_bfb_props(
            [list(w) for w in walks], SEGS, list(cns), set(invalid), graphf, {})
        return round(fb_bwp, 4), round(nfb_bwp, 4), round(bfb_cwp, 4), has_ec, list(nonbfb_inds), list(bfb_inds)

    def test_two_foldback_walks_pass(self):
        self.assertEqual(self.props([FB_A, FB_B], [3, 3]), (1.0, 0.0, 1.0, False, [], [0, 1]))

    def test_one_walk_with_two_foldbacks_fails_by_default(self):
        self.assertEqual(self.props([FB_TWO], [3]), (0, 0, 0, False, [], [0]))

    def test_interchromosomal_walk_is_not_bfb_but_adds_weights(self):
        # FB weight 3 x 3, distal weight 3 (the chr1 -> chr2 junction)
        self.assertEqual(self.props([FB_INTERCHROM, FB_A, FB_B], [3, 3, 3]), (0.75, 0.25, 1.0, False, [], [1, 2]))
        self.assertEqual(self.props([FB_INTERCHROM, FB_B], [3, 3]), (0, 0, 0, False, [], [1]))

    def test_encompassing_cycle_adds_no_breaks(self):
        # everted edge joins the cycle's front and back: no break weight, counted as a non-BFB cycle
        self.assertEqual(self.props([TANDEM_CYCLE, FB_A, FB_B], [2, 3, 3], graph=EVERTED_GRAPH),
                         (1.0, 0.0, 0.75, False, [0], [1, 2]))

    def test_tandem_cycle_without_everted_edge_is_distal(self):
        self.assertEqual(self.props([TANDEM_CYCLE, FB_A, FB_B], [2, 3, 3]), (0.75, 0.25, 0.75, False, [0], [1, 2]))

    def test_steps_between_small_segments_are_skipped(self):
        self.assertEqual(self.props([TINY_FB, FB_B], [3, 3]), (0, 0, 0, False, [], [1]))

    def test_tiny_excursion_at_foldback_is_elided(self):
        self.assertEqual(self.props([ELIDED, FB_B], [3, 3]), (1.0, 0.0, 1.0, False, [], [0, 1]))

    def test_trivial_long_path_adds_linear_weight(self):
        self.assertEqual(self.props([FB_A, FB_B, TRIVIAL], [3, 3, 3]), (0.6667, 0.0, 1.0, False, [], [0, 1]))

    def test_interchrom_walks_used_only_without_bfb_walks(self):
        two_fb = [0, 1, 2, 3, -3, -2, 2, 3, 5, 0]   # two foldbacks, then a chr1 -> chr2 junction
        closed = two_fb[1:-1]
        with config(min_bfb_walks=1):
            self.assertEqual(self.props([two_fb], [3]), (0, 0, 0, False, [], []))
            self.assertEqual(self.props([closed], [3])[3:], (False, [0], []))
            with config(bfb_allow_interchrom_walks=True):
                self.assertEqual(self.props([two_fb], [3]), (0.6667, 0.3333, 1.0, False, [], [0]))
                self.assertEqual(self.props([closed], [3]), (0.5, 0.5, 1.0, False, [], [0]))
                # the foldback gate still applies
                self.assertEqual(self.props([FB_INTERCHROM], [3])[:3], (0, 0, 0))
                # an ordinary BFB walk takes precedence
                self.assertEqual(self.props([two_fb, FB_TWO], [3, 3])[5], [1])

    def test_linear_walk_weight_scales_linear_weight(self):
        # CycleExtractor value 0: long SV-free paths do not dilute the foldback share
        with config(bfb_linear_walk_weight=0.5):
            self.assertEqual(self.props([FB_A, FB_B, TRIVIAL], [3, 3, 6]), (0.6667, 0.0, 1.0, False, [], [0, 1]))
        with config(bfb_linear_walk_weight=0.0):
            self.assertEqual(self.props([FB_INTERCHROM, FB_A, FB_B, TRIVIAL], [3, 3, 3, 30]),
                             (0.75, 0.25, 1.0, False, [], [1, 2]))

    def test_low_foldback_weight_fails(self):
        self.assertEqual(self.props([FB_A, FB_B], [0.7, 0.7]), (0, 0, 0, False, [], [0, 1]))

    def test_invalid_bfb_walks_give_nothing(self):
        self.assertEqual(self.props([FB_A, FB_B], [3, 3], invalid={0, 1}), (0, 0, 0, False, [], []))
        # an invalid BFB walk still counts toward the walk gate when another is valid
        self.assertEqual(self.props([FB_A, FB_B], [3, 3], invalid={0}), (1.0, 0.0, 1.0, False, [], [0, 1]))

    def test_walk_gate_parameters(self):
        # CycleExtractor values: one BFB walk is enough if it holds two foldbacks
        with config(min_bfb_walks=1):
            self.assertEqual(self.props([FB_TWO], [3]), (1.0, 0.0, 1.0, False, [], [0]))
            self.assertEqual(self.props([FB_A], [3]), (0, 0, 0, False, [], [0]))
        with config(min_bfb_foldbacks=3):
            self.assertEqual(self.props([FB_A, FB_B], [3, 3]), (0, 0, 0, False, [], [0, 1]))
        with config(min_fb_break_weight=6):
            self.assertEqual(self.props([FB_A, FB_B], [3, 3]), (0, 0, 0, False, [], [0, 1]))


class WalkStepLabelTests(unittest.TestCase):
    def labels(self, walk, everted=frozenset()):
        return [x for x in label_walk_steps(normalize_walk(walk, SEGS), SEGS, everted)]

    def test_normalize(self):
        self.assertEqual(normalize_walk(FB_A, SEGS), [1, 2, 3, -3, -2])
        self.assertEqual(normalize_walk(TANDEM_CYCLE, SEGS), [1, 2, 3, 4, 1])
        self.assertEqual(normalize_walk(ELIDED, SEGS), [2, 3, -3, -2])
        self.assertEqual(normalize_walk([0, 0], SEGS), [])

    def test_labels(self):
        self.assertEqual(self.labels(FB_A), [(REFERENCE, False), (REFERENCE, False), (FOLDBACK, False), (REFERENCE, False)])
        self.assertEqual(self.labels(FB_INTERCHROM)[-1], (DISTAL, True))
        self.assertEqual(self.labels(TANDEM_CYCLE)[-1], (DISTAL, False))
        self.assertEqual(self.labels(TINY_FB), [(SKIPPED, False)])
        self.assertEqual(self.labels(SPLIT_FB), [(SKIPPED, False), (FOLDBACK, False), (SKIPPED, False)])
        self.assertEqual(self.labels(SPLIT_REF), [(SKIPPED, False)])
        self.assertEqual(set(self.labels(TANDEM_CYCLE, {("chr1", 1080000, "chr1", 1000000)})), {(ENCOMPASSED, False)})

    def step_labels(self, walk, segs=SEGS):
        return [label for label, _ in label_walk_steps(walk, segs, set())]

    def test_simple_inversion_is_distal_when_enabled(self):
        for walk in ([1, -2, 3], [-3, 2, -1]):
            with config(bfb_skip_simple_inversions=False):
                self.assertEqual(self.step_labels(walk), [FOLDBACK, FOLDBACK])
            with config(bfb_skip_simple_inversions=True):
                self.assertEqual(self.step_labels(walk), [DISTAL, DISTAL], walk)

    def test_simple_inversion_of_contiguous_run(self):
        with config(bfb_skip_simple_inversions=True):
            self.assertEqual(self.step_labels([1, -3, -2, 4]), [DISTAL, REFERENCE, DISTAL])

    def test_simple_inversion_across_the_ends_of_a_closed_walk(self):
        with config(bfb_skip_simple_inversions=True):
            for walk in ([1, -2, 3, 1], [-2, 3, 1, -2], [3, 1, -2, 3]):
                self.assertNotIn(FOLDBACK, self.step_labels(walk), walk)

    def test_returning_foldbacks_stay_foldbacks(self):
        with config(bfb_skip_simple_inversions=True):
            for walk in ([1, 2, -2, 2, 3], [1, 2, -2, -1], [2, -2, 3], [1, -2, 2]):
                self.assertIn(FOLDBACK, self.step_labels(walk), walk)
                self.assertNotIn(DISTAL, self.step_labels(walk), walk)

    def test_inversion_with_large_flanking_deletion_stays_foldback(self):
        segs = dict(SEGS)
        segs[3] = ("chr1", 1050000, 1060000)   # 10 kbp lost between the inverted segment 2 and segment 3
        with config(bfb_skip_simple_inversions=True):
            self.assertEqual(self.step_labels([1, -2, 3], segs), [FOLDBACK, FOLDBACK])

    def test_everted_edge_keys(self):
        with TemporaryDirectory() as d:
            g = os.path.join(d, "g.txt")
            with open(g, "w") as f:
                f.write(EVERTED_GRAPH + PLAIN_GRAPH + "discordant\t1:500+->1:100-\t3\t10\t0\n")
            self.assertEqual(everted_edge_keys(g, False), {("chr1", 1080000, "chr1", 1000000), ("1", 500, "1", 100)})
            self.assertIn(("chr1", 500, "chr1", 100), everted_edge_keys(g, True))


if __name__ == "__main__":
    unittest.main()
