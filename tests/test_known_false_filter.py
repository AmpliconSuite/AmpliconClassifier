import os
import shutil
import sys
import tempfile
import unittest
from collections import defaultdict

from intervaltree import IntervalTree

import _pathfix  # noqa: F401
from ampclasslib import known_false_filter as kff
from ampclasslib.ac_util import add_chr_aliases, breakpoint

MIN_SCORE, MIN_JACCARD, MAX_SMALL_SV = 0.855, 0.90, 1000
MIN_SHARE, PRIVATE_CN = 0.65, 4.5
NO_MATCH = ([], None, None, None, None)


def tree(text):
    return kff.parse_segments(text)


def cn_tree(*segs):
    """segs: (chrom, start, end, cn) -> {chrom: IntervalTree} with CN as data, as parse_bpg returns."""
    t = defaultdict(IntervalTree)
    for chrom, start, end, cn in segs:
        t[chrom].addi(start, end, cn)
    return t


def sv(text, cn=None):
    bp = kff.parse_svs(text)[0]
    return breakpoint(bp.lchrom, bp.lpos, bp.rchrom, bp.rpos, cn=cn, ldir=bp.ldir, rdir=bp.rdir)


def row(event_id, segments, svs="."):
    return kff.KnownFalseRow(event_id, segments, svs, kff.parse_segments(segments), kff.parse_svs(svs))


def match(feature_svs, feature_segments, stored):
    return kff.match_row(kff.parse_svs(feature_svs), tree(feature_segments), stored,
                         MIN_SCORE, MIN_JACCARD, MAX_SMALL_SV)


def model(event_id, footprint, junctions=()):
    m = kff.EventModel(event_id)
    for chrom, start, end in footprint:
        m.add_footprint(chrom, start, end)
    for end1, end2 in junctions:
        m.add_junction(end1, end2)
    m.finalize()
    return m


def match_all(bps, seg_tree, ev):
    return kff.match_feature(bps, seg_tree, ev, MIN_SCORE, MIN_JACCARD, MAX_SMALL_SV, MIN_SHARE, PRIVATE_CN)


GRAPH_HEADER = ("SequenceEdge: StartPosition, EndPosition, PredictedCopyCount, AverageCoverage, Size, "
                "NumberOfReadsMapped\n")
BP_HEADER = ("BreakpointEdge: StartPosition->EndPosition, PredictedCopyCount, NumberOfReadPairs, "
             "HomologySizeIfAvailable(<0ForInsertions), Homology/InsertionSequence\n")


def write_graph(path, seqs, svs):
    with open(path, "w") as out:
        out.write(GRAPH_HEADER)
        for chrom, start, end, cn in seqs:
            out.write("sequence\t{0}:{1}-\t{0}:{2}+\t{3}\t10.0\t{4}\t100\n".format(chrom, start, end, cn, end - start))
        out.write(BP_HEADER)
        for edge, cn, reads in svs:
            out.write("discordant\t{}\t{}\t{}\tNone\tNone\n".format(edge, cn, reads))


class ParsingTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def test_parse_segments_and_svs(self):
        t = kff.parse_segments("chr2:100-200;chr2:300-400")
        self.assertEqual(sorted((iv.begin, iv.end) for iv in t["chr2"]), [(100, 200), (300, 400)])
        bps = kff.parse_svs("chr2:100-->chr2:400+")
        self.assertEqual((bps[0].lchrom, bps[0].lpos, bps[0].ldir, bps[0].rpos, bps[0].rdir),
                         ("chr2", 100, "-", 400, "+"))
        self.assertEqual(kff.parse_svs("."), [])

    def test_bad_segment_raises(self):
        with self.assertRaises(ValueError):
            kff.parse_segments("chr1:500-100")

    def test_read_event_list(self):
        path = os.path.join(self.tmp, "events.tsv")
        with open(path, "w") as out:
            out.write("#list_version\t0.9\n#reference\tGRCh38\n#free comment\n")
            out.write("event_id\tsegments\tsvs\tpeople\tgnomad_sv\tadmitted\tnotes\n")
            out.write("1\tchr6:1000-2000\t.\t5\tno\t2026-12-03\tx\n")
            out.write("2\tchr2:100-200;chr2:300-400\tchr2:200+->chr2:300-\t3\tno\t2026-12-03\ty\n")
        ev = kff.read_event_list(path)
        self.assertEqual((ev.version, ev.reference, len(ev.rows)), ("0.9", "GRCh38", 2))
        self.assertEqual(len(ev.rows[1].breakpoints), 1)
        self.assertEqual([r.event_id for r in ev.candidate_rows(tree("chr2:150-160"))], ["2"])
        self.assertEqual(ev.candidate_rows(tree("chr3:150-160")), [])
        self.assertEqual(ev.models, {})

    def write_pair(self, reference, list_version="1", fp_reference=None, fp_version="1", extra=""):
        events = os.path.join(self.tmp, "events.tsv")
        with open(events, "w") as out:
            out.write("#list_version\t{}\n#reference\t{}\nevent_id\tsegments\tsvs\n".format(list_version, reference))
            out.write("1\tchr6:1000-2000\t.\n")
        fp = os.path.join(self.tmp, "footprints.tsv")
        with open(fp, "w") as out:
            out.write("#reference\t{}\n#event_list_version\t{}\n".format(fp_reference or reference, fp_version))
            out.write("\t".join(kff.FOOTPRINT_HEADER) + "\n")
            out.write("1\tfootprint\tchr6:500-2500\t.\t.\t.\n")
            out.write("1\tjunction\tchr6:750-1250\tchr6:1750-2250\t-+\t4\n")
            out.write("1\tsegdup_junction\tchr6:5000-6000\tchr9:7000-8000\t++\t3\n")
            out.write(extra)
        return events, fp

    def test_read_footprints(self):
        events, fp = self.write_pair("GRCh38")
        ev = kff.read_event_list(events, fp)
        m = ev.models["1"]
        self.assertEqual(m.footprint_overlap("chr6", 0, 10000), 2000)
        self.assertEqual(len(m.junctions), 2)
        self.assertEqual([x.event_id for x in ev.candidate_models(tree("chr6:2400-2600"))], ["1"])
        self.assertEqual(ev.candidate_models(tree("chr6:2500-2600")), [])

    def test_bare_list_strips_footprint_names(self):
        events, fp = self.write_pair("GRCh37")
        m = kff.read_event_list(events, fp).models["1"]
        self.assertEqual(m.footprint_overlap("6", 0, 10000), 2000)
        self.assertTrue(m.has_junction(sv("6:1000-->6:2000+")))

    def test_footprint_reference_mismatch_raises(self):
        events, fp = self.write_pair("GRCh38", fp_reference="GRCh37")
        with self.assertRaises(ValueError):
            kff.read_event_list(events, fp)

    def test_footprint_version_mismatch_warns(self):
        events, fp = self.write_pair("GRCh38", list_version="2", fp_version="1")
        with self.assertLogs(kff.logger, level="WARNING"):
            kff.read_event_list(events, fp)

    def test_unknown_kind_raises(self):
        events, fp = self.write_pair("GRCh38", extra="1\tblob\tchr6:1-2\t.\t.\t.\n")
        with self.assertRaises(ValueError):
            kff.read_event_list(events, fp)


class ShippedListTests(unittest.TestCase):
    def check_list(self, ref):
        ev = kff.load_event_list(ref)
        self.assertIsNotNone(ev)
        self.assertNotEqual(ev.version, "NA")
        self.assertTrue(all(r.event_id.isdigit() for r in ev.rows))
        ids = [int(r.event_id) for r in ev.rows]
        self.assertEqual(ids, sorted(ids))
        self.assertEqual(sorted(set(ids)), list(range(1, max(ids) + 1)))
        # every shipped event has a footprint
        self.assertEqual(set(ev.models), set(r.event_id for r in ev.rows))
        return ev

    def test_grch38_list_loads(self):
        self.assertEqual(self.check_list("GRCh38").reference, "GRCh38")

    def test_grch37_list_loads(self):
        ev = self.check_list("GRCh37")
        self.assertEqual(ev.reference, "GRCh37")
        self.assertTrue(all(not c.startswith("chr") for r in ev.rows for c in r.segment_tree))

    def test_viral_uses_grch38_files(self):
        self.assertEqual(kff.event_list_path("GRCh38_viral"), kff.event_list_path("GRCh38"))
        self.assertEqual(kff.footprint_path("GRCh38_viral"), kff.footprint_path("GRCh38"))

    def test_hg19_and_grch37_share_one_list(self):
        self.assertEqual(kff.event_list_path("hg19"), kff.event_list_path("GRCh37"))
        self.assertEqual(kff.footprint_path("hg19"), kff.footprint_path("GRCh37"))
        self.assertTrue(kff.event_list_path("GRCh37").endswith("known_false_events_GRCh37.tsv"))
        self.assertTrue(kff.footprint_path("GRCh37").endswith("known_false_footprints_GRCh37.tsv"))

    def test_other_references_have_no_list(self):
        for ref in ("mm10", "GRCm38"):
            self.assertIsNone(kff.load_event_list(ref))

    def test_shipped_footprints_cover_their_stored_rows(self):
        # the builder unites each footprint with its event's stored rows; footprint events must be list events
        for ref in ("GRCh38", "GRCh37"):
            ev = kff.load_event_list(ref)
            self.assertTrue(set(ev.models) <= {r.event_id for r in ev.rows}, ref)
            for r in ev.rows:
                m = ev.models.get(r.event_id)
                if m is None:
                    continue
                for chrom, t in r.segment_tree.items():
                    for iv in t:
                        self.assertEqual(m.footprint_overlap(chrom, iv.begin, iv.end), iv.end - iv.begin,
                                         "{} event {} {}".format(ref, r.event_id, r.segments))

    def test_every_row_svs_touch_its_segments(self):
        # parse_bpg keeps only SVs with both ends inside the feature, so a stored SV must touch its segments
        for ref in ("GRCh38", "GRCh37"):
            for r in kff.load_event_list(ref).rows:
                for bp in r.breakpoints:
                    for chrom, pos in ((bp.lchrom, bp.lpos), (bp.rchrom, bp.rpos)):
                        near = r.segment_tree[chrom][pos - 1:pos + 2]
                        if not near:
                            # GRCh38 event 14 row D carries an SV whose far end lies between segments; allow it only there
                            self.assertEqual((ref, r.event_id), ("GRCh38", "14"), "{} {}:{}".format(r.segments, chrom, pos))


class NoSVRowTests(unittest.TestCase):
    stored = row("1", "chr6:296100-382500")

    def test_identical_flags(self):
        self.assertTrue(match(".", "chr6:296100-382500", self.stored)[0])

    def test_end_jitter_above_cutoff_flags(self):
        flag, _score, jac = match(".", "chr6:290000-382500", self.stored)
        self.assertTrue(flag)
        self.assertLess(jac, 0.98)

    def test_jaccard_below_cutoff_does_not_flag(self):
        flag, _score, jac = match(".", "chr6:280000-382500", self.stored)
        self.assertFalse(flag)
        self.assertLess(jac, MIN_JACCARD)

    def test_small_inversion_like_sv_is_ignored(self):
        flag = match("chr6:305299-->chr6:305461-", "chr6:296100-382500", self.stored)[0]
        self.assertTrue(flag)

    def test_small_sv_still_needs_jaccard(self):
        flag = match("chr6:305299-->chr6:305461-", "chr6:280000-382500", self.stored)[0]
        self.assertFalse(flag)

    def test_large_sv_is_not_ignored(self):
        flag = match("chr6:300000-->chr6:310000-", "chr6:296100-382500", self.stored)[0]
        self.assertFalse(flag)

    def test_interchromosomal_sv_is_not_ignored(self):
        flag = match("chr6:300000+->chr7:300100-", "chr6:296100-382500", self.stored)[0]
        self.assertFalse(flag)


class SVRowTests(unittest.TestCase):
    stored = row("8", "chr2:57171634-57220091", "chr2:57171634-->chr2:57220090+")

    def test_same_sv_within_tolerance_flags(self):
        flag, score, _jac = match("chr2:57171634-->chr2:57220084+", "chr2:57171634-57220085", self.stored)
        self.assertTrue(flag)
        self.assertGreaterEqual(score, MIN_SCORE)

    def test_sv_beyond_tolerance_does_not_flag(self):
        flag = match("chr2:57171637-->chr2:57219693+", "chr2:57171634-57219694", self.stored)[0]
        self.assertFalse(flag)

    def test_feature_without_sv_flags_by_jaccard(self):
        flag, score, _jac = match(".", "chr2:57171634-57220091", self.stored)
        self.assertTrue(flag)
        self.assertLessEqual(score, 0.25)

    def test_feature_without_sv_below_jaccard_does_not_flag(self):
        self.assertFalse(match(".", "chr2:57100000-57220091", self.stored)[0])

    def test_own_large_sv_needs_score_despite_jaccard(self):
        flag, score, jac = match("chr2:57180000-->chr2:57200000+", "chr2:57171634-57220091", self.stored)
        self.assertFalse(flag)
        self.assertGreaterEqual(jac, MIN_JACCARD)
        self.assertLess(score, MIN_SCORE)


class EventModelTests(unittest.TestCase):
    # footprint chr6:100000-200000; one junction (windows +-250 around 120000- and 180000+); one segdup pair
    def setUp(self):
        self.m = model("3", [("chr6", 100000, 200000)], [
            (("chr6", 119750, 120250, "-"), ("chr6", 179750, 180250, "+")),
            (("chr1", 1000, 5000, "+"), ("chr1", 90000, 94000, "+"))])

    def test_junction_within_window_both_ends(self):
        self.assertTrue(self.m.has_junction(sv("chr6:120200-->chr6:179800+")))
        self.assertTrue(self.m.has_junction(sv("chr6:179800+->chr6:120200-")))  # ends listed the other way round
        self.assertTrue(self.m.has_junction(sv("chr6:120250-->chr6:180250+")))  # windows are closed

    def test_junction_outside_window_or_wrong_orientation(self):
        self.assertFalse(self.m.has_junction(sv("chr6:120300-->chr6:180000+")))
        self.assertFalse(self.m.has_junction(sv("chr6:120000+->chr6:180000+")))
        self.assertFalse(self.m.has_junction(sv("chr6:120000-->chr7:180000+")))

    def test_segdup_junction_any_offset(self):
        self.assertTrue(self.m.has_junction(sv("chr1:1200+->chr1:93500+")))
        self.assertFalse(self.m.has_junction(sv("chr1:1200+->chr1:95500+")))

    def test_copy_share_weights_by_copies_above_base(self):
        # 100 kb inside at CN 6.5 (2 copies over 4.5) and 100 kb outside at CN 8.5 (4 copies): share 1/3
        feat = cn_tree(("chr6", 100000, 200000, 6.5), ("chr6", 200000, 300000, 8.5))
        self.assertAlmostEqual(kff.copy_share(feat, self.m), 1.0 / 3)
        self.assertEqual(kff.copy_share(cn_tree(("chr6", 300000, 400000, 8.0)), self.m), 0.0)

    def test_match_model_share_cutoff(self):
        inside = cn_tree(("chr6", 100000, 200000, 7.0), ("chr6", 200000, 230000, 7.0))
        flag, share = kff.match_model([], inside, self.m, MIN_SHARE, MAX_SMALL_SV, PRIVATE_CN)
        self.assertTrue(flag)
        self.assertAlmostEqual(share, 100.0 / 130)
        half = cn_tree(("chr6", 150000, 250000, 7.0))
        self.assertFalse(kff.match_model([], half, self.m, MIN_SHARE, MAX_SMALL_SV, PRIVATE_CN)[0])

    def test_private_sv_rules(self):
        feat = cn_tree(("chr6", 100000, 200000, 7.0))

        def flag(bps):
            return kff.match_model(bps, feat, self.m, MIN_SHARE, MAX_SMALL_SV, PRIVATE_CN)[0]

        self.assertTrue(flag([sv("chr6:120100-->chr6:180100+", cn=20.0)]))  # in the junction set: any CN
        self.assertTrue(flag([sv("chr6:130000-->chr6:150000+", cn=2.0)]))  # private, low CN
        self.assertFalse(flag([sv("chr6:130000-->chr6:150000+", cn=4.5)]))  # private, CN at the limit
        self.assertTrue(flag([sv("chr6:130000-->chr6:130800+", cn=30.0)]))  # private but small: ignored


class FeatureMatchTests(unittest.TestCase):
    def setUp(self):
        self.ev = kff.KnownFalseEventList("t", "GRCh38", [
            row("1", "chr6:296100-382500"), row("1", "chr6:256500-382500"),
            row("8", "chr2:57171634-57220091", "chr2:57171634-->chr2:57220090+")], "x",
            {"1": model("1", [("chr6", 250000, 400000)])})

    def test_no_overlap(self):
        self.assertEqual(match_all([], cn_tree(("chr9", 1, 1000, 6.0)), self.ev), NO_MATCH)

    def test_row_and_footprint(self):
        ids, _score, jac, share, basis = match_all([], cn_tree(("chr6", 256500, 382500, 6.0)), self.ev)
        self.assertEqual((ids, basis), (["1"], "both"))
        self.assertAlmostEqual(jac, 1.0)
        self.assertAlmostEqual(share, 1.0)

    def test_footprint_only(self):
        # a 2-segment feature inside the footprint with a private low-CN SV: fails the row test
        feat = cn_tree(("chr6", 260000, 300000, 9.0), ("chr6", 330000, 395000, 9.0))
        ids, _score, jac, share, basis = match_all([sv("chr6:300000+->chr6:330000-", cn=1.0)], feat, self.ev)
        self.assertEqual((ids, basis), (["1"], "footprint"))
        self.assertLess(jac, MIN_JACCARD)

    def test_row_only(self):
        ids, _s, _j, share, basis = match_all([], cn_tree(("chr2", 57171634, 57220091, 6.0)), self.ev)
        self.assertEqual((ids, share, basis), (["8"], None, "row"))

    def test_high_cn_private_sv_blocks_footprint(self):
        feat = cn_tree(("chr6", 260000, 300000, 9.0), ("chr6", 330000, 395000, 9.0))
        ids, _s, _j, share, basis = match_all([sv("chr6:300000+->chr6:330000-", cn=9.0)], feat, self.ev)
        self.assertEqual((ids, basis), ([], None))
        self.assertAlmostEqual(share, 1.0)


class EndToEndTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def registry(self, name, ftype, graph, intervals, amplicon="amplicon1"):
        return {"feature_type": ftype, "graph_path": graph, "intervals": intervals, "sample_name": name,
                "amplicon_number": amplicon}

    def flag(self, reg, ev):
        return kff.match_known_false_features(reg, ev, None, False, MIN_SCORE, MIN_JACCARD, MAX_SMALL_SV,
                                             MIN_SHARE, PRIVATE_CN)

    def test_match_and_summarize(self):
        g1 = os.path.join(self.tmp, "s1_amplicon1_graph.txt")
        write_graph(g1, [("chr2", 57100000, 57171633, 2.0), ("chr2", 57171634, 57220084, 6.0),
                         ("chr2", 57220085, 57300000, 2.0)],
                    [("chr2:57171634-->chr2:57220084+", 6.0, 30)])
        g2 = os.path.join(self.tmp, "s2_amplicon1_graph.txt")
        write_graph(g2, [("chr6", 296100, 382499, 5.5)], [])
        g3 = os.path.join(self.tmp, "s3_amplicon1_graph.txt")
        write_graph(g3, [("chr8", 127700000, 128000000, 30.0)], [])
        g4 = os.path.join(self.tmp, "s4_amplicon1_graph.txt")
        write_graph(g4, [("chr6", 260000, 300000, 9.0), ("chr6", 330000, 395000, 9.0)],
                    [("chr6:300000+->chr6:330000-", 1.0, 5)])
        ev = kff.KnownFalseEventList("t", "GRCh38", [
            row("1", "chr6:296100-382500"),
            row("8", "chr2:57171634-57220091", "chr2:57171634-->chr2:57220090+")], "x",
            {"1": model("1", [("chr6", 250000, 400000)])}, "/somewhere/known_false_footprints_GRCh38.tsv")
        reg = {
            "s1_amplicon1_ecDNA_1": self.registry("s1", "ecDNA", g1, {"chr2": [(57171634, 57220085)]}),
            "s2_amplicon1_Linear_1": self.registry("s2", "Linear", g2, {"chr6": [(296100, 382500)]}),
            "s3_amplicon1_ecDNA_1": self.registry("s3", "ecDNA", g3, {"chr8": [(127700000, 128000001)]}),
            "s3_amplicon1_Virus_1": self.registry("s3", "Virus", g3, {"chr8": [(127700000, 128000001)]}),
            "s4_amplicon1_Complex-non-cyclic_1": self.registry(
                "s4", "Complex-non-cyclic", g4, {"chr6": [(260000, 300001), (330000, 395001)]}),
        }
        res = self.flag(reg, ev)
        self.assertEqual(res["s1_amplicon1_ecDNA_1"][0], ["8"])
        self.assertEqual(res["s1_amplicon1_ecDNA_1"][4], "row")
        self.assertEqual(res["s2_amplicon1_Linear_1"][0], ["1"])
        self.assertEqual(res["s2_amplicon1_Linear_1"][4], "both")
        self.assertEqual(res["s4_amplicon1_Complex-non-cyclic_1"][0], ["1"])
        self.assertEqual(res["s4_amplicon1_Complex-non-cyclic_1"][4], "footprint")
        self.assertEqual(res["s3_amplicon1_ecDNA_1"], NO_MATCH)
        self.assertNotIn("s3_amplicon1_Virus_1", res)
        n, per_event, per_basis = kff.summarize(res)
        self.assertEqual((n, per_event), (3, {"8": 1, "1": 2}))
        self.assertEqual(dict(per_basis), {"row": 1, "both": 1, "footprint": 1})
        self.assertEqual(kff.describe_match(res["s4_amplicon1_Complex-non-cyclic_1"]),
                         "event 1; basis footprint; row score 0.149, row Jaccard 0.418, footprint copy share 1.000")

    def test_bare_name_list_matches_chr_and_bare_graphs(self):
        # one GRCh37 list (bare names) must flag hg19 graphs ("chr6") and GRCh37 graphs ("6") alike
        ev = kff.KnownFalseEventList("t", "GRCh37", [
            kff.KnownFalseRow("1", "6:296100-382500", ".", kff.parse_segments("6:296100-382500"), []),
            kff.KnownFalseRow("2", "16:21594442-22621469", "16:22710750+->16:21594441+",
                              kff.parse_segments("16:21509685-21594442;16:22621469-22710751"),
                              kff.parse_svs("16:22710750+->16:21594441+"))], "x",
            {"3": model("3", [("9", 1000, 50000)])})
        reg = {}
        for chrom in ("chr6", "6"):
            g = os.path.join(self.tmp, "{}_amplicon1_graph.txt".format(chrom))
            write_graph(g, [(chrom, 296100, 382499, 5.5)], [])
            reg[chrom + "_amplicon1_Linear_1"] = self.registry(chrom, "Linear", g, {chrom: [(296100, 382500)]})
        for chrom in ("chr16", "16"):
            g = os.path.join(self.tmp, "{}_amplicon1_graph.txt".format(chrom))
            write_graph(g, [(chrom, 21509685, 21594441, 7.0), (chrom, 22621469, 22710750, 7.0)],
                        [("{0}:22710750+->{0}:21594441+".format(chrom), 7.0, 20)])
            reg[chrom + "_amplicon1_Linear_1"] = self.registry(
                chrom, "Linear", g, {chrom: [(21509685, 21594442), (22621469, 22710751)]})
        for chrom in ("chr9", "9"):
            g = os.path.join(self.tmp, "{}9_amplicon1_graph.txt".format(chrom))
            write_graph(g, [(chrom, 2000, 40000, 8.0)], [])
            reg[chrom + "9_amplicon1_Linear_1"] = self.registry(chrom, "Linear", g, {chrom: [(2000, 40001)]})
        res = self.flag(reg, ev)
        self.assertEqual(res["chr6_amplicon1_Linear_1"][0], ["1"])
        self.assertEqual(res["6_amplicon1_Linear_1"][0], ["1"])
        self.assertEqual(res["chr16_amplicon1_Linear_1"][0], ["2"])
        self.assertEqual(res["16_amplicon1_Linear_1"][0], ["2"])
        self.assertEqual(res["chr99_amplicon1_Linear_1"][0], ["3"])
        self.assertEqual(res["99_amplicon1_Linear_1"][0], ["3"])

    def test_grch38_list_keeps_chr_names(self):
        ev = kff.KnownFalseEventList("t", "GRCh38", [row("1", "chr6:296100-382500")], "x")
        g = os.path.join(self.tmp, "bare_amplicon1_graph.txt")
        write_graph(g, [("6", 296100, 382499, 5.5)], [])
        reg = {"bare_amplicon1_Linear_1": self.registry("bare", "Linear", g, {"6": [(296100, 382500)]})}
        self.assertEqual(self.flag(reg, ev)["bare_amplicon1_Linear_1"], NO_MATCH)

    def test_add_chr_tag(self):
        # --add_chr_tag: AC parses cycles (hence feature intervals) and graphs with "chr" added, so a bare-name
        # graph matches the GRCh38 list (chr names) and the GRCh37 list (bare names) alike
        g = os.path.join(self.tmp, "bare_amplicon1_graph.txt")
        write_graph(g, [("6", 296100, 382499, 5.5)], [])
        reg = {"bare_amplicon1_Linear_1": self.registry("bare", "Linear", g, {"chr6": [(296100, 382500)]})}
        for ref, chrom in (("GRCh38", "chr6"), ("GRCh37", "6")):
            ev = kff.KnownFalseEventList("t", ref, [row("1", chrom + ":296100-382500")], "x")
            res = kff.match_known_false_features(reg, ev, None, True, MIN_SCORE, MIN_JACCARD, MAX_SMALL_SV,
                                                 MIN_SHARE, PRIVATE_CN)
            self.assertEqual(res["bare_amplicon1_Linear_1"][0], ["1"], ref)

    def test_add_chr_tag_low_complexity_mask(self):
        # --ref GRCh37 --add_chr_tag: the GRCh37 mask uses bare names but graph names are tagged; AC aliases the
        # mask under both names, so a masked segment stays masked and cannot match
        g = os.path.join(self.tmp, "bare_amplicon1_graph.txt")
        write_graph(g, [("6", 296100, 382499, 5.5)], [])
        reg = {"bare_amplicon1_Linear_1": self.registry("bare", "Linear", g, {"chr6": [(296100, 382500)]})}
        ev = kff.KnownFalseEventList("t", "GRCh37", [row("1", "6:296100-382500")], "x")
        lcD = defaultdict(IntervalTree)
        lcD["6"].addi(290000, 390000)
        res = kff.match_known_false_features(reg, ev, add_chr_aliases(lcD), True, MIN_SCORE, MIN_JACCARD,
                                             MAX_SMALL_SV, MIN_SHARE, PRIVATE_CN)
        self.assertEqual(res["bare_amplicon1_Linear_1"][0], [])

    def test_add_chr_aliases(self):
        lcD = defaultdict(IntervalTree)
        lcD["6"].addi(0, 10)
        lcD["chr6"].addi(20, 30)
        lcD["chrX"].addi(5, 6)
        out = add_chr_aliases(lcD)
        self.assertEqual(sorted(out), ["6", "X", "chr6", "chrX"])
        self.assertEqual(out["6"], out["chr6"])
        self.assertEqual(len(out["chr6"]), 2)
        self.assertTrue(out["X"].overlaps(5, 6))


if __name__ == "__main__":
    unittest.main()
