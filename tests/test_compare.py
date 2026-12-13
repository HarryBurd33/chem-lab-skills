"""Only synthetic measurements are used, without launching native software."""
import contextlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

from chem_lab import cli
from chem_lab.mnova import measurements
from chem_lab.verification import compare_series


SERIES = dict(nucleus="1H", frequency_mhz=60, x_step_ppm=-0.001, x_start_ppm=10, values=[0, 1, 2, 0])


class ReadbackTests(unittest.TestCase):
    def test_coercions_cannot_pass_as_identical(self):
        for invalid in ([False, True, 2, 0], ["0", 1, 2, 0], [0, None, 2, 0],
                        [0, 1, 2], [1], [[0, 1], [2, 0]], [10**400, 1, 2, 0]):
            bad = dict(SERIES, values=invalid)
            for left, right in ((bad, SERIES), (SERIES, bad), (bad, bad)):
                with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                    compare_series(left, right)

    def test_lossy_integer_cannot_alias_adjacent_sample(self):
        high = dict(SERIES, values=[2**53 + 1, 1, 2, 0])
        low = dict(SERIES, values=[2**53, 1, 2, 0])
        with self.assertRaises(ValueError):
            compare_series(high, low)
        with self.assertRaises(ValueError):
            measurements(high, [])

    def test_unequal_lengths_and_first_changed_point(self):
        diff = compare_series(SERIES, dict(SERIES, values=[0, 1, 2, 0, 1]))
        self.assertFalse(diff["matches"])
        self.assertIsNone(diff["max_absolute_difference"])
        self.assertEqual(diff["first_difference_index"], 4)
        diff = compare_series(SERIES, dict(SERIES, values=[0, 1, 2.000000000000001, 1]))
        self.assertFalse(diff["matches"])
        self.assertEqual(diff["first_difference_index"], 2)
        self.assertEqual(diff["max_absolute_difference"], 1)

    def test_unrepresentable_difference_is_explicit_and_valid_json(self):
        one = dict(SERIES, values=[1e308, 0, 0, 0])
        two = dict(SERIES, values=[-1e308, 0, 0, 0])
        diff = compare_series(one, two)
        self.assertFalse(diff["matches"])
        self.assertIsNone(diff["max_absolute_difference"])
        self.assertTrue(diff["difference_overflow"])
        json.dumps(diff, allow_nan=False)

    def test_prefix_difference_is_reported_before_length_change(self):
        diff = compare_series(SERIES, dict(SERIES, values=[0, 2, 2, 0, 1]))
        self.assertEqual(diff["first_difference_index"], 1)


class CompareCommandTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.a, self.b = self.root / "ref series.json", self.root / "second.json"
        for path in (self.a, self.b):
            path.write_text(json.dumps(SERIES))

    def run_check(self, status, actual=None):
        before = {file: file.read_bytes() for file in self.root.iterdir()}
        out, err = io.StringIO(), io.StringIO()
        command = ["chem-lab", "nmr", "compare", "--expected", str(self.a), "--actual", str(actual or self.b)]
        with patch.object(sys, "argv", command), patch("chem_lab.verification.mnova_run") as invoke:
            with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
                if status:
                    with self.assertRaises(SystemExit) as stop:
                        cli.main()
                    self.assertEqual(stop.exception.code, status)
                else:
                    cli.main()
            invoke.assert_not_called()
        self.assertEqual(before, {file: file.read_bytes() for file in self.root.iterdir()})
        if status == 2:
            self.assertEqual(out.getvalue(), "")
            return json.loads(err.getvalue())
        self.assertEqual(err.getvalue(), "")
        return json.loads(out.getvalue())

    def test_identical_separate_files(self):
        result = self.run_check(0)
        self.assertTrue(result["matches"])
        self.assertIsNone(result["first_difference_index"])
        self.assertNotIn("values", result)

    def test_metadata_only_difference(self):
        self.b.write_text(json.dumps(dict(SERIES, x_start_ppm=11)))
        result = self.run_check(1)
        self.assertFalse(result["matches"])
        self.assertTrue(result["values_identical"])
        self.assertEqual(result["metadata_mismatches"]["x_start_ppm"], {"expected": 10, "actual": 11})

    def test_point_difference(self):
        self.b.write_text(json.dumps(dict(SERIES, values=[0, 1, 0, 0])))
        self.assertEqual(self.run_check(1)["first_difference_index"], 2)

    def test_rejects_duplicate_fields_even_in_nested_metadata(self):
        for prefix in ('"values": [0,0,0,0],', '"meta": {"a": 1, "a": 2},'):
            self.b.write_text("{" + prefix + json.dumps(SERIES)[1:])
            self.assertIn("Duplicate JSON field", self.run_check(2)["error"])

    def test_nonfinite_and_truncated_json(self):
        for text in ("NaN", "Infinity", "-Infinity", "1e999", "1e-999", "unfinished"):
            self.b.write_text('{"other":' + text + ',' + json.dumps(SERIES)[1:])
            self.assertIn("Invalid JSON", self.run_check(2)["error"])

    def test_missing_and_same_file_paths(self):
        self.assertIn("files", self.run_check(2, self.root / "missing")["error"])
        self.assertIn("distinct files", self.run_check(2, self.a)["error"])
        link = self.root / "alias.json"
        link.hardlink_to(self.a)
        self.assertIn("distinct files", self.run_check(2, link)["error"])

    def test_duplicate_analysis_fails_before_job_creation(self):
        self.b.write_text('{"summary": "first", "summary": "second"}')
        target = self.root / "report"
        command = ["chem-lab", "nmr", "report", "--job", str(self.root), "--analysis", str(self.b),
                   "--out", str(target)]
        err = io.StringIO()
        with patch.object(sys, "argv", command), contextlib.redirect_stderr(err), self.assertRaises(SystemExit):
            cli.main()
        self.assertIn("Duplicate JSON field", json.loads(err.getvalue())["error"])
        self.assertFalse(target.exists())
