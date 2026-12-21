import os
import tempfile
import unittest

import _pathfix  # noqa: F401
from ampclasslib import ecDNA_context as ctx


def graph_text(chrom):
    # one 100 kb segment at CN 20, closed into a circle by a discordant edge, in flat CN 2 background. A second
    # (deletion-type) junction keeps the single-junction fallback from calling the context without cycles.
    c = chrom
    return "\n".join([
        "SequenceEdge: StartPosition, EndPosition, PredictedCN, AverageCoverage, Size, NumberReadsMapped",
        "sequence\t{c}:800000-\t{c}:999999+\t2.0\t10\t200000\t100".format(c=c),
        "sequence\t{c}:1000000-\t{c}:1099999+\t20.0\t100\t100000\t1000".format(c=c),
        "sequence\t{c}:1100000-\t{c}:1299999+\t2.0\t10\t200000\t100".format(c=c),
        "BreakpointEdge: StartPosition->EndPosition, PredictedCN, NumberOfReadPairs, HomologySizeIfAvailable(<0ForInsertions), Homology/InsertionSequence",
        "concordant\t{c}:999999+->{c}:1000000-\t2.0\t10\t0\tNone".format(c=c),
        "concordant\t{c}:1099999+->{c}:1100000-\t2.0\t10\t0\tNone".format(c=c),
        "discordant\t{c}:1099999+->{c}:1000000-\t18.0\t200\t0\tNone".format(c=c),
        "discordant\t{c}:999999+->{c}:1100000-\t2.0\t10\t0\tNone".format(c=c),
    ]) + "\n"


def cycles_text(cycle_class):
    lines = ["List of cycle segments", "Segment\t1\tchr1\t1000000\t1099999"]
    tail = ";CycleClass=" + cycle_class if cycle_class else ""
    lines.append("Cycle=1;Copy_count=18.0;Length=100000;IsCyclicPath=True" + tail + ";Segments=1+")
    return "\n".join(lines) + "\n"


class EcDNAContextTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.tmp.cleanup()

    def write(self, name, text):
        path = os.path.join(self.tmp.name, name)
        with open(path, "w") as f:
            f.write(text)
        return path

    def test_drop_invalid_cycles(self):
        cycles = [{"Cycle": "1", "CycleClass": "ecDNA-like"}, {"Cycle": "2", "CycleClass": "Invalid"},
                  {"Cycle": "3", "CycleClass": "BFB-like_Invalid"}, {"Cycle": "4"}]
        self.assertEqual([c["Cycle"] for c in ctx.drop_invalid_cycles(cycles)], ["1", "4"])

    def test_invalid_cycle_does_not_shape_context(self):
        graph = self.write("s_amplicon1_graph.txt", graph_text("chr1"))
        bed = self.write("s_amplicon1_ecDNA_1_intervals.bed", "chr1\t1000000\t1100000\n")
        valid = ctx.fetch_context(graph, self.write("valid_cycles.txt", cycles_text("ecDNA-like")), bed_file=bed)
        invalid = ctx.fetch_context(graph, self.write("invalid_cycles.txt", cycles_text("Invalid")), bed_file=bed)
        raw = ctx.fetch_context(graph, self.write("raw_cycles.txt", cycles_text(None)), bed_file=bed)
        no_cycles = ctx.fetch_context(graph, self.write("none_cycles.txt", "Segment\t1\tchr1\t1000000\t1099999\n"),
                                      bed_file=bed)
        self.assertNotEqual(valid, "Unknown")
        self.assertEqual(raw, valid)  # raw AA cycles files carry no CycleClass and keep every cycle
        self.assertEqual(invalid, no_cycles)
        self.assertEqual(invalid, "Unknown")

    def test_add_chr_tag_keeps_edges(self):
        bare = self.write("bare_graph.txt", graph_text("1"))
        chr_graph = self.write("chr_graph.txt", graph_text("chr1"))
        regions = ctx.read_bed_file(self.write("b.bed", "1\t1000000\t1100000\n"), add_chr_tag=True)
        tagged = ctx.filter_graph_with_bed(bare, regions, add_chr_tag=True)
        reference = ctx.filter_graph_with_bed(chr_graph, regions, add_chr_tag=False)
        self.assertEqual(tagged, reference)
        self.assertIn("discordant", [e["type"] for e in tagged[1]])


if __name__ == "__main__":
    unittest.main()
