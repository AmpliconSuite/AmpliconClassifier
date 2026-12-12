import unittest

import _pathfix  # noqa: F401
import amplicon_classifier as ac
from ampclasslib.classification_records import AmpliconRecord, collect_amplicon_records

SV_HEADER = ["chrom1", "pos1", "chrom2", "pos2", "sv_type", "read_support", "features", "orientation",
             "pos1_flanking_coordinate", "pos2_flanking_coordinate", "homology_length", "homology_sequence"]


def record(sample, amp, features, classification, segs, cycles, svs=(), fan=False, cycles_basename=None,
           extra_features=None, bfb_sources=None):
    """
    features: {feature name: {chrom: [(start, end)]}}; segs: {seg_id: (chrom, start, end)} (inclusive ends, as
    AA cycles files); cycles: lists of signed segment IDs; svs: (chrom1, pos1, chrom2, pos2).
    cycles_basename lets the annotated cycles file name differ from the sample name, as it can in real runs.
    """
    extra_features = extra_features or {}
    registry, f2g, f2i = {}, {}, {}
    for name, ivals in features.items():
        fid = "{}_{}_{}".format(sample, amp, name)
        ftype, fnum = name.rsplit("_", 1)
        registry[fid] = {"feature_id": fid, "sample_name": sample, "amplicon_number": amp, "feature_type": ftype,
                         "feature_number": fnum, "graph_path": "g", "cycles_path": "c", "intervals": ivals}
        f2g[fid] = "g"
        f2i[fid] = ivals
    sv_lines = [list(SV_HEADER)] + [[c1, p1, c2, p2, "x", 5, ac.sv_feature_labels(features, c1, p1, c2, p2),
                                     "+-", 0, 0, "0", "None"] for c1, p1, c2, p2 in svs]
    basename = cycles_basename or "{}_{}".format(sample, amp)
    return AmpliconRecord(
        sample_name=sample, amplicon_number=amp, cycles_file=basename + "_cycles.txt", graph_file="g",
        feature_gene_entry=[sample, amp, {k: {"GENE_" + k: object()} for k in features},
                            {k: {} for k in features}],
        annotated_cycles_entry=[basename + "_annotated_cycles.txt", cycles, [10.0] * len(cycles), segs, [], [], [],
                                []],
        breakpoint_graph_lines=sv_lines,
        feature_dict=dict({k: dict(v) for k, v in features.items()}, **extra_features),
        prop_dict={k: (1, 2, 3) for k in features},
        classification=classification, dvalues=[],
        bfbarchitect_summary={"bfb_sources": bfb_sources} if bfb_sources else {},
        fan_result={"decision": "FAN" if fan else "not_FAN", "probability": 0.9 if fan else 0.1, "features": {}},
        feature_complexity={(sample, amp, k): (1, 1, 1) for k in features},
        ec_count=classification[3], feature_registry=registry, full_featname_to_graph=f2g,
        full_featname_to_intervals=f2i,
    )


class RemoveFeaturesTests(unittest.TestCase):
    def setUp(self):
        segs = {1: ("chr1", 100, 199), 2: ("chr1", 200, 299), 3: ("chr2", 1000, 1999)}
        two_ec = record("s1", "amplicon1",
                        {"ecDNA_1": {"chr1": [(100, 300)]}, "ecDNA_2": {"chr2": [(1000, 2000)]}},
                        ("Cyclic", True, False, 2), segs, [[1, 2], [3]],
                        svs=[("chr1", 150, "chr1", 250), ("chr2", 1100, "chr2", 1900)])
        linear = record("s1", "amplicon2", {"Linear_1": {"chr3": [(0, 5000)]}}, ("Linear", False, False, 0),
                        {1: ("chr3", 0, 4999)}, [[0, 1, 0]])
        ec_fan = record("s2", "amplicon1", {"ecDNA_1": {"chr4": [(0, 1000)]}, "FAN_1": {"chr5": [(0, 9000)]}},
                        ("Cyclic", True, False, 1), {1: ("chr4", 0, 999), 2: ("chr5", 0, 8999)}, [[1], [0, 2, 0]],
                        fan=True, cycles_basename="renamed_s2_amplicon1")
        self.res = collect_amplicon_records([two_ec, linear, ec_fan])

    def test_one_of_two_ecdna(self):
        removed = ac.remove_features(self.res, ["s1_amplicon1_ecDNA_2"], "test")
        self.assertEqual(removed, {"s1_amplicon1_ecDNA_2"})
        self.assertEqual(self.res.AMP_classifications[0], ("Cyclic", True, False, 1))
        self.assertEqual(self.res.samp_to_ec_count["s1"], 1)
        self.assertEqual(list(self.res.fd_list[0]), ["ecDNA_1"])
        self.assertEqual(list(self.res.prop_list[0]), ["ecDNA_1"])
        self.assertEqual(list(self.res.ftgd_list[0][2]), ["ecDNA_1"])
        self.assertNotIn(("s1", "amplicon1", "ecDNA_2"), self.res.featComplexityD)
        self.assertNotIn("s1_amplicon1_ecDNA_2", self.res.feature_registry)
        self.assertNotIn("s1_amplicon1_ecDNA_2", self.res.records[0].feature_registry)
        self.assertNotIn("s1_amplicon1_ecDNA_2", self.res.full_featname_to_graph)
        self.assertEqual(self.res.ftci_list[0][6], [1])  # the chr2 cycle
        self.assertEqual([line[6] for line in self.res.bpgi_list[0][1:]], ["ecDNA", "None"])
        self.assertEqual(self.res.bpgi_list[0][0], SV_HEADER)

    def test_only_feature_gives_no_fscna(self):
        ac.remove_features(self.res, ["s1_amplicon2_Linear_1"], "test")
        self.assertEqual(self.res.AMP_classifications[1], (ac.NO_FSCNA_CLASS, False, False, 0))
        self.assertEqual(self.res.fd_list[1], {})
        self.assertEqual(self.res.samp_to_ec_count["s1"], 2)

    def test_all_features_of_sample(self):
        ac.remove_features(self.res, ["s1_amplicon1_ecDNA_1", "s1_amplicon1_ecDNA_2", "s1_amplicon2_Linear_1"], "t")
        self.assertEqual(self.res.AMP_classifications[0], (ac.NO_FSCNA_CLASS, False, False, 0))
        self.assertEqual(self.res.samp_to_ec_count["s1"], 0)
        self.assertEqual(self.res.ftci_list[0][6], [0, 1])

    def test_ecdna_removed_fan_kept(self):
        # the old --filter_similar code made this amplicon No-FSCNA although its FAN remained
        ac.remove_features(self.res, ["s2_amplicon1_ecDNA_1"], "test")
        self.assertEqual(self.res.AMP_classifications[2], ("Cyclic", False, False, 0))
        self.assertEqual(self.res.fan_results[2]["decision"], "FAN")
        self.assertEqual(list(self.res.fd_list[2]), ["FAN_1"])
        self.assertEqual(self.res.samp_to_ec_count["s2"], 0)
        # cycles are found through the record, not by parsing the (renamed) cycles file name
        self.assertEqual(self.res.ftci_list[2][6], [0])

    def test_fan_removes_whole_amplicon(self):
        removed = ac.remove_features(self.res, ["s2_amplicon1_FAN_1"], "test")
        self.assertEqual(removed, {"s2_amplicon1_FAN_1", "s2_amplicon1_ecDNA_1"})
        self.assertEqual(self.res.AMP_classifications[2], (ac.NO_FSCNA_CLASS, False, False, 0))
        self.assertEqual(self.res.fan_results[2]["decision"], "not_FAN")
        self.assertEqual(self.res.fan_results[2]["removed_by"], "test")
        self.assertEqual(self.res.fd_list[2], {})
        self.assertEqual(self.res.samp_to_ec_count["s2"], 0)

    def test_unknown_and_repeated_ids(self):
        ac.remove_features(self.res, ["nope_amplicon9_Linear_1"], "test")
        self.assertEqual(self.res.AMP_classifications[1], ("Linear", False, False, 0))
        ac.remove_features(self.res, ["s1_amplicon1_ecDNA_2"], "test")
        ac.remove_features(self.res, ["s1_amplicon1_ecDNA_2"], "test")
        self.assertEqual(self.res.AMP_classifications[0], ("Cyclic", True, False, 1))
        self.assertEqual(self.res.samp_to_ec_count["s1"], 1)

    def test_unknown_remainder_does_not_keep_amplicon(self):
        # annotation adds 'unknown_1' (the rest of an ecDNA/BFB amplicon), sometimes empty; it is not reportable
        for unknown in ({}, {"chr7": [(5000, 9000)]}):
            res = collect_amplicon_records([record(
                "s3", "amplicon1", {"ecDNA_1": {"chr7": [(0, 1000)]}}, ("Cyclic", True, False, 1),
                {1: ("chr7", 0, 999)}, [[1]], extra_features={"unknown_1": unknown})])
            ac.remove_features(res, ["s3_amplicon1_ecDNA_1"], "test")
            self.assertEqual(res.AMP_classifications[0], (ac.NO_FSCNA_CLASS, False, False, 0), unknown)

    def test_adjacent_cycle_not_invalidated(self):
        # feature intervals end one past their last base: removing [100, 200) must not touch a segment at 200
        res = collect_amplicon_records([record(
            "s4", "amplicon1", {"ecDNA_1": {"chr1": [(100, 200)]}, "ecDNA_2": {"chr1": [(200, 300)]}},
            ("Cyclic", True, False, 2), {1: ("chr1", 100, 199), 2: ("chr1", 200, 299)}, [[1], [2]])])
        ac.remove_features(res, ["s4_amplicon1_ecDNA_1"], "test")
        self.assertEqual(res.ftci_list[0][6], [0])

    def test_bfb_sources_cleared_with_last_bfb(self):
        res = collect_amplicon_records([record(
            "s5", "amplicon1", {"BFB_1": {"chr9": [(0, 50000)]}}, ("Cyclic", False, True, 0),
            {1: ("chr9", 0, 49999)}, [[1]], bfb_sources="BFBArchitect")])
        ac.remove_features(res, ["s5_amplicon1_BFB_1"], "test")
        self.assertEqual(res.AMP_classifications[0], (ac.NO_FSCNA_CLASS, False, False, 0))
        self.assertEqual(res.bfbarchitect_summaries[0]["bfb_sources"], "NA")

    def test_records_stay_consistent(self):
        ac.remove_features(self.res, ["s1_amplicon1_ecDNA_2", "s2_amplicon1_FAN_1"], "test")
        again = collect_amplicon_records(self.res.records)
        self.assertEqual(dict(again.samp_to_ec_count), dict(self.res.samp_to_ec_count))
        self.assertEqual(again.featComplexityD, self.res.featComplexityD)
        self.assertEqual(again.full_featname_to_graph, self.res.full_featname_to_graph)
        self.assertEqual(again.AMP_classifications, self.res.AMP_classifications)


class FanIntervalTests(unittest.TestCase):
    def test_fan_intervals_use_end_plus_one(self):
        # AA sequence edges end on their last base; feature intervals store end + 1 like the other feature types,
        # so adjacent edges merge and an SV at the last base lies inside the feature
        edges = [{"chrom": "chr1", "start": 100, "end": 199}, {"chrom": "chr1", "start": 200, "end": 299},
                 {"chrom": None, "start": -1, "end": -1}]
        ivals = ac._get_intervals_from_seq_edges(edges)
        self.assertEqual(ivals, {"chr1": [(100, 200), (200, 300)]})
        fd = {"FAN_1": ivals}
        ac.merge_intervals(fd)
        self.assertEqual(fd["FAN_1"]["chr1"], [(100, 300)])


if __name__ == "__main__":
    unittest.main()
