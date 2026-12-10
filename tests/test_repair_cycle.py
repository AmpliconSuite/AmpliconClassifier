import unittest

import _pathfix  # noqa: F401
from ampclasslib.ac_util import closes_inside_span, repair_cycle

# CE segmentation of a chr19 amplicon (PCAWG DO218411 amplicon7). The CN > sig_amp region is segment 5 only;
# a tandem duplication 33087512+ -> 33086984- spans it.
CE_SEGS = {0: (None, 0, 0),
           1: ("chr19", 32700626, 32718599), 2: ("chr19", 32718600, 32720367),
           3: ("chr19", 32720368, 32721352), 4: ("chr19", 32721353, 33086983),
           5: ("chr19", 33086984, 33087512), 6: ("chr19", 33087513, 33623250)}
# AA segmentation of the same amplicon: segments run to the interval end and overlap.
AA_SEGS = {0: (None, 0, 0),
           1: ("chr19", 32700626, 33623250), 2: ("chr19", 32720368, 33623250),
           3: ("chr19", 32721353, 33623250), 4: ("chr19", 33086984, 33087512)}
XT, YT = ("chr19", 33086984), ("chr19", 33087513)


def repair(cycle, segs):
    return repair_cycle(cycle, segs, [], XT, YT, True)


class RepairCycleTests(unittest.TestCase):
    def test_reference_adjacent_steps_not_bridged(self):
        # foldback walk: crosses the region's edges only along the reference
        self.assertEqual(repair([0, -6, -5, -4, 3, 4, 5, 6, 0], CE_SEGS), [0, -6, -5, -4, 3, 4, 5, 6, 0])
        self.assertEqual(repair([0, 2, 3, 4, 5, 6, 0], CE_SEGS), [0, 2, 3, 4, 5, 6, 0])

    def test_aa_walk_unchanged(self):
        self.assertEqual(repair([0, -2, 3, 0], AA_SEGS), [0, -2, 3, 0])

    def test_everted_edge_jump_still_bridged(self):
        # two copies of the region joined by the tandem duplication, open at the region's ends
        self.assertEqual(repair([0, 5, 5, 0], CE_SEGS), [5, 5])
        self.assertEqual(repair([0, -5, -5, 0], CE_SEGS), [-5, -5])

    def test_bridged_same_as_merged_segments(self):
        # the jump is tested at the same positions whether the region is split (CE) or one segment (AA)
        split = {0: (None, 0, 0), 1: ("chr19", 33086984, 33087200), 2: ("chr19", 33087201, 33087512)}
        self.assertEqual(repair([0, 1, 2, 1, 2, 0], split), [1, 2, 1, 2])
        self.assertEqual(repair([0, 5, 5, 0], CE_SEGS), [5, 5])

    def test_closing_junction_outside_span_not_bridged(self):
        # the jump passes, but closing would join 33623250 (end of 6) to 32721353 (start of 4), far outside the span
        self.assertEqual(repair([0, 4, 5, 5, 6, 0], CE_SEGS), [0, 4, 5, 5, 6, 0])
        self.assertEqual(repair([0, -6, -5, -5, -4, 0], CE_SEGS), [0, -6, -5, -5, -4, 0])

    def test_closes_inside_span(self):
        segs = {0: (None, 0, 0), 1: ("chr19", 33086000, 33087000), 2: ("chr19", 33087001, 33088500),
                3: ("chr19", 33084000, 33087000), 4: ("chr7", 33086984, 33087512)}
        self.assertTrue(closes_inside_span([0, 1, 2, 0], segs, XT, YT))       # ends 984 and 987 bp out: within slack
        self.assertFalse(closes_inside_span([0, 3, 2, 0], segs, XT, YT))      # entry 2,984 bp before xt
        self.assertFalse(closes_inside_span([0, 1, 4, 0], segs, XT, YT))      # exit on another chromosome
        self.assertTrue(closes_inside_span([0, -2, -1, 0], segs, XT, YT))     # reverse walk: entry = end, exit = start


if __name__ == "__main__":
    unittest.main()
