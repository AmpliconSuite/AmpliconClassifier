"""classifyAmpliconProfile(): the decomposition-class rule cascade on synthetic mass profiles."""
import contextlib
import unittest

import _pathfix  # noqa: F401
from amplicon_classifier import categories, classifyAmpliconProfile
from ampclasslib.ac_util import ConfigVars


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


def profile(**mass):
    p = {c: 0.0 for c in categories}
    for k, v in mass.items():
        p[{"invalid": "No amp/Invalid", "linear": "Linear", "trivial": "Trivial cycle", "cnc": "Complex-non-cyclic",
           "cc": "Complex-cyclic", "virus": "Virus"}[k]] = v
    return p


def classify(p, rearr_e=0, comp_cyc=0, cyc=0, over_min_cn=1000000, hybrid=False):
    return classifyAmpliconProfile(p, rearr_e, comp_cyc, cyc, over_min_cn, hybrid)


class AmpliconProfileClassTests(unittest.TestCase):
    def test_cyclic(self):
        self.assertEqual(classify(profile(trivial=0.5, linear=0.5), cyc=20000), "Cyclic")
        self.assertEqual(classify(profile(linear=1.0), cyc=20000, hybrid=True), "Cyclic")

    def test_complex_mass(self):
        self.assertEqual(classify(profile(cnc=0.4, linear=0.6), rearr_e=2), "Complex-non-cyclic")
        self.assertEqual(classify(profile(cnc=0.4, linear=0.6), rearr_e=1), "Linear")
        self.assertEqual(classify(profile(cnc=0.4, linear=0.6), rearr_e=2, over_min_cn=4000), "Linear")

    def test_invalid_mass_branch(self):
        self.assertEqual(classify(profile(invalid=0.2, linear=0.8), rearr_e=5), "Complex-non-cyclic")
        self.assertEqual(classify(profile(invalid=0.2, linear=0.8), rearr_e=4), "Linear")
        # too little Linear relative to Invalid: falls through to the largest category
        self.assertEqual(classify(profile(invalid=0.9, linear=0.1), rearr_e=5), "No amp/Invalid")

    def test_no_invalid_mass_uses_largest_category(self):
        self.assertEqual(classify(profile(linear=0.9, cnc=0.1), rearr_e=9), "Linear")
        self.assertEqual(classify(profile()), "No amp/Invalid")

    def test_rearrangement_rule_without_invalid_mass(self):
        # CycleExtractor values: no Invalid mass needed; amplified length floor
        with config(rearr_cnc_require_invalid_mass=False, rearr_cnc_min_amp_len=5000):
            self.assertEqual(classify(profile(linear=0.9, cnc=0.1), rearr_e=9), "Complex-non-cyclic")
            self.assertEqual(classify(profile(linear=0.9, cnc=0.1), rearr_e=4), "Linear")
            self.assertEqual(classify(profile(linear=0.9, cnc=0.1), rearr_e=9, over_min_cn=2000), "Linear")
            self.assertEqual(classify(profile(invalid=0.2, linear=0.8), rearr_e=5, over_min_cn=2000), "Linear")
            # only a Linear result is changed
            self.assertEqual(classify(profile(virus=0.6, linear=0.4), rearr_e=9), "Virus")
            self.assertEqual(classify(profile(invalid=0.9, linear=0.1), rearr_e=9), "No amp/Invalid")
        with config(rearr_cnc_min_edges=10):
            self.assertEqual(classify(profile(invalid=0.2, linear=0.8), rearr_e=9), "Linear")


if __name__ == "__main__":
    unittest.main()
