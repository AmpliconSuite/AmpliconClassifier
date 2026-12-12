"""CycleExtractor parameter profile: config defaults and validation, header detection, per-amplicon scoping."""
import os
import unittest
from tempfile import TemporaryDirectory

import _pathfix  # noqa: F401
import amplicon_classifier as ac
from ampclasslib.ac_util import ConfigVars, config_overrides, cycles_file_source
from ampclasslib.config_params import DEFAULT_CONFIG, validate_config

CE_CYCLES = "#CycleExtractor 1.1.0\nInterval\t1\tchr1\t100\t900\nList of cycle segments\nSegment\t1\tchr1\t100\t900\n" \
            "Cycle=1;Copy_count=5.0;Segments=0+,1+,0-\n"
AA_CYCLES = "Interval\t1\tchr1\t100\t900\nList of cycle segments\nSegment\t1\tchr1\t100\t900\n" \
            "Cycle=1;Copy_count=5.0;Segments=0+,1+,0-\n"


class ConfigTests(unittest.TestCase):
    def test_configvars_defaults_match_default_config(self):
        for key, value in DEFAULT_CONFIG.items():
            self.assertEqual(getattr(ConfigVars, key), value, key)

    def test_missing_keys_are_filled(self):
        config = {}
        validate_config(config)
        self.assertEqual(config, DEFAULT_CONFIG)
        self.assertIsNot(config["cycleextractor_overrides"], DEFAULT_CONFIG["cycleextractor_overrides"])

    def test_overrides_merge_key_by_key(self):
        config = {"cycleextractor_overrides": {"min_bfb_walks": 2, "cycCut": 0.2}}
        validate_config(config)
        self.assertEqual(config["cycleextractor_overrides"],
                         {"rearr_cnc_require_invalid_mass": False, "rearr_cnc_min_amp_len": 5000, "min_bfb_walks": 2,
                          "bfb_linear_walk_weight": 0.0, "bfb_allow_interchrom_walks": True, "bfb_skip_simple_inversions": True,
                          "compCycContCut": 500000, "compCycHighCN": 0, "fb_break_weight_prop": 0.3, "nofscna_count_cnc": False,
                          "cycCut": 0.2})

    def test_invalid_values_rejected(self):
        for bad in ({"cycleextractor_overrides": {"no_such_param": 1}},
                    {"cycleextractor_overrides": {"cycleextractor_overrides": {}}},
                    {"cycleextractor_overrides": {"min_bfb_walks": -1}},
                    {"cycleextractor_overrides": []},
                    {"rearr_cnc_require_invalid_mass": 1},
                    {"min_bfb_walks": True},
                    {"min_bfb_foldbacks": "2"}):
            with self.assertRaises(ValueError, msg=str(bad)):
                validate_config(bad)


class ProfileSelectionTests(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()

    def tearDown(self):
        self.tmp.cleanup()

    def write(self, name, text):
        path = os.path.join(self.tmp.name, name)
        with open(path, "w") as f:
            f.write(text)
        return path

    def test_header_detection(self):
        self.assertEqual(cycles_file_source(self.write("ce.txt", CE_CYCLES)), "CycleExtractor")
        self.assertIsNone(cycles_file_source(self.write("aa.txt", AA_CYCLES)))

    def test_overrides_only_for_cycleextractor(self):
        self.assertEqual(ac.parameter_overrides_for(self.write("ce.txt", CE_CYCLES)),
                         ("CycleExtractor", ConfigVars.cycleextractor_overrides))
        self.assertEqual(ac.parameter_overrides_for(self.write("aa.txt", AA_CYCLES)), (None, {}))

    def test_overrides_are_scoped(self):
        before = (ConfigVars.min_bfb_walks, ConfigVars.rearr_cnc_require_invalid_mass)
        with self.assertRaises(RuntimeError):
            with config_overrides({"min_bfb_walks": 1, "rearr_cnc_require_invalid_mass": False}):
                self.assertEqual((ConfigVars.min_bfb_walks, ConfigVars.rearr_cnc_require_invalid_mass), (1, False))
                raise RuntimeError
        self.assertEqual((ConfigVars.min_bfb_walks, ConfigVars.rearr_cnc_require_invalid_mass), before)


if __name__ == "__main__":
    unittest.main()
