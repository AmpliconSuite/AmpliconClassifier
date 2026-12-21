import json
import logging
import os
import subprocess
import sys
import unittest
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import mock

import _pathfix  # noqa: F401
from ampclasslib import config_params
from ampclasslib.ac_util import ConfigVars, set_config_vars
from ampclasslib.config_params import (
    DEFAULT_CONFIG,
    config_differences,
    create_default_config_file,
    load_config,
    nondefault_parameter_lines,
)

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


class ConfigVarsRestored(unittest.TestCase):
    """set_config_vars changes class attributes of ConfigVars; put them back after each test."""

    def setUp(self):
        self._saved = {key: getattr(ConfigVars, key) for key in DEFAULT_CONFIG if hasattr(ConfigVars, key)}

    def tearDown(self):
        for key, value in self._saved.items():
            setattr(ConfigVars, key, value)


class ConfigPrecedenceTests(ConfigVarsRestored):
    def _load(self, tmpdir, values, **flags):
        path = os.path.join(tmpdir, "custom.json")
        with open(path, "w") as f:
            json.dump(values, f)
        args = SimpleNamespace(min_flow=None, decomposition_strictness=None, min_size=None)
        for key, value in flags.items():
            setattr(args, key, value)
        set_config_vars(load_config(path), args)

    def test_config_file_values_take_effect_without_flags(self):
        with TemporaryDirectory() as tmpdir:
            self._load(tmpdir, {"min_flow": 3.0, "decomposition_strictness": 0.25, "cycCut": 0.2})
        self.assertEqual(ConfigVars.min_flow, 3.0)
        self.assertEqual(ConfigVars.decomposition_strictness, 0.25)
        self.assertEqual(ConfigVars.cycCut, 0.2)

    def test_flags_override_config_file(self):
        with TemporaryDirectory() as tmpdir:
            self._load(tmpdir, {"min_flow": 3.0, "decomposition_strictness": 0.25, "minCycleSize": 7000},
                       min_flow=2.0, decomposition_strictness=0.5, min_size=9000)
        self.assertEqual(ConfigVars.min_flow, 2.0)
        self.assertEqual(ConfigVars.decomposition_strictness, 0.5)
        self.assertEqual(ConfigVars.minCycleSize, 9000)


class NonDefaultLoggingTests(unittest.TestCase):
    def test_defaults_give_one_line(self):
        self.assertEqual(nondefault_parameter_lines(json.loads(json.dumps(DEFAULT_CONFIG))),
                         ["All configuration parameters have their default values"])

    def test_changed_values_are_listed_with_defaults(self):
        effective = json.loads(json.dumps(DEFAULT_CONFIG))
        effective["cycCut"] = 0.2
        effective["bfbarchitect_deletion"] = False
        effective["cycleextractor_overrides"]["min_bfb_walks"] = 3
        self.assertEqual(nondefault_parameter_lines(effective), [
            "Non-default parameters in effect:",
            "  cycCut = 0.2 (default 0.12)",
            "  bfbarchitect_deletion = false (default true)",
            "  cycleextractor_overrides.min_bfb_walks = 3 (default 1)",
        ])

    def test_bool_and_number_are_different(self):
        self.assertEqual(config_differences({"bfbarchitect_deletion": 1}),
                         [("bfbarchitect_deletion", 1, True)])
        self.assertEqual(config_differences({"min_flow": 1}), [])


class DefaultConfigFileTests(unittest.TestCase):
    def _restore(self, tmpdir, content):
        path = os.path.join(tmpdir, "default_config.json")
        if content is not None:
            with open(path, "w") as f:
                f.write(content)
        with mock.patch.object(config_params, "get_default_config_path", return_value=path):
            with self.assertLogs(level="INFO") as logs:
                create_default_config_file()
        with open(path) as f:
            self.assertEqual(json.load(f), DEFAULT_CONFIG)
        return logs.records

    def test_edited_values_are_restored_with_a_warning(self):
        edited = dict(DEFAULT_CONFIG, min_flow=3.0, cycCut=0.2)
        with TemporaryDirectory() as tmpdir:
            records = self._restore(tmpdir, json.dumps(edited))
        self.assertEqual([r.levelname for r in records], ["WARNING"])
        message = records[0].getMessage()
        self.assertIn("were NOT used", message)
        self.assertIn("  min_flow = 3.0 (running with 1.0)", message)
        self.assertIn("  cycCut = 0.2 (running with 0.12)", message)
        self.assertIn("--config <file>", message)

    def test_only_missing_keys_is_not_a_warning(self):
        partial = dict(DEFAULT_CONFIG)
        del partial["min_flow"]
        with TemporaryDirectory() as tmpdir:
            records = self._restore(tmpdir, json.dumps(partial))
        self.assertEqual([(r.levelname, r.getMessage()) for r in records],
                         [("INFO", "Updated default config file")])

    def test_unreadable_file_is_restored_with_a_warning(self):
        with TemporaryDirectory() as tmpdir:
            records = self._restore(tmpdir, "{not json")
        self.assertEqual([r.levelname for r in records], ["WARNING"])
        self.assertIn("could not be read", records[0].getMessage())

    def test_matching_file_is_left_alone(self):
        with TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "default_config.json")
            with open(path, "w") as f:
                json.dump(DEFAULT_CONFIG, f, indent=4)
            before = os.stat(path).st_mtime_ns
            # assertNoLogs needs Python 3.10; AC supports 3.9, so log a sentinel and check it is the only record.
            with mock.patch.object(config_params, "get_default_config_path", return_value=path):
                with self.assertLogs(level="INFO") as logs:
                    create_default_config_file()
                    logging.getLogger().info("sentinel")
            self.assertEqual([r.getMessage() for r in logs.records], ["sentinel"])
            self.assertEqual(os.stat(path).st_mtime_ns, before)


class CommandLineTests(unittest.TestCase):
    """Run amplicon_classifier.py far enough to log its parameters; it then stops on the missing summary map."""

    def _run(self, tmpdir, *extra):
        input_file = os.path.join(tmpdir, "missing.input")
        open(input_file, "w").close()
        out = os.path.join(tmpdir, "out", "run")
        cmd = [sys.executable, os.path.join(REPO_ROOT, "amplicon_classifier.py"), "-i", input_file,
               "--ref", "GRCh38", "-o", out] + list(extra)
        subprocess.run(cmd, capture_output=True, text=True, cwd=tmpdir)
        with open(out + ".log") as f:
            return f.read()

    def test_config_file_values_reach_the_log(self):
        with TemporaryDirectory() as tmpdir:
            config = os.path.join(tmpdir, "custom.json")
            with open(config, "w") as f:
                json.dump({"min_flow": 3.0, "decomposition_strictness": 0.25, "cycCut": 0.2}, f)
            log = self._run(tmpdir, "--config", config)
        self.assertIn("Non-default parameters in effect:", log)
        self.assertIn("  min_flow = 3.0 (default 1.0)", log)
        self.assertIn("  decomposition_strictness = 0.25 (default 0.1)", log)
        self.assertIn("  cycCut = 0.2 (default 0.12)", log)

    def test_flag_overrides_config_file(self):
        with TemporaryDirectory() as tmpdir:
            config = os.path.join(tmpdir, "custom.json")
            with open(config, "w") as f:
                json.dump({"min_flow": 3.0}, f)
            log = self._run(tmpdir, "--config", config, "--min_flow", "2")
        self.assertIn("  min_flow = 2.0 (default 1.0)", log)
        self.assertNotIn("min_flow = 3.0", log)

    def test_default_run_says_nothing_differs(self):
        with TemporaryDirectory() as tmpdir:
            log = self._run(tmpdir)
        self.assertIn("All configuration parameters have their default values", log)


if __name__ == "__main__":
    unittest.main()
