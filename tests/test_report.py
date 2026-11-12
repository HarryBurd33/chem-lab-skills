from copy import deepcopy
import json
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

from rdkit import Chem

from chem_lab import report as reports
from chem_lab.data import hash_tree
from chem_lab.structures import prepare


class ReportTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name).resolve()
        self.job = self.root / "workup"
        self.job.mkdir()
        self.out = self.root / "review"
        self.scripts = self.root / "scripts"
        self.scripts.mkdir()
        (self.scripts / "report.qs").write_text("CONFIG_JSON", encoding="utf-8")
        candidates = [
            prepare(smiles, self.job / f"candidate-{number}")
            for number, smiles in enumerate(("CCO", "CC(=O)C"), start=1)
        ]
        self.write_json(self.job / "request.json", {"candidates": candidates})
        self.write_json(self.job / "manifest.json", {
            "status": "processed_requires_review", "candidates": candidates, "reference": None,
            "experiment": {"path": "sample/10", "nucleus": "1H", "solvent": "CDCl3"},
        })
        values = [0.0] * 21
        for index, height in [(3, 2), (6, 4), (9, 2)]:
            values[index] = height
        self.series = {"nucleus": "1H", "frequency_mhz": 400, "x_start_ppm": 2, "x_step_ppm": -0.005, "values": values}
        self.write_json(self.job / "series.json", self.series)
        (self.job / "workup.mnova").write_bytes(b"original native project")
        self.analysis = {
            "summary": "Synthetic fixture interpretation.",
            "quality_review": {"phase": "acceptable", "baseline": "acceptable", "referencing": "acceptable"},
            "candidate_assessments": [
                {"candidate": 1, "conclusion": "consistent", "support": ["Fixture matches the measured group."],
                 "contradictions": [], "limitations": ["Single synthetic region."]},
                {"candidate": 2, "conclusion": "contradicted", "support": [],
                 "contradictions": ["Fixture comparison records a contradiction."], "limitations": []},
            ],
            "regions": [
                {"label": "Reviewed group", "from": 1.99, "to": 1.95, "role": "analyte", "protons": 2,
                 "candidate": 1, "atoms": [2], "assignment": "H-A", "evidence": "Reviewed lines."},
            ],
            "normalize": "Reviewed group",
            "multiplets": [
                {"label": "m1", "region": "Reviewed group", "multiplicity": "resolved lines",
                 "peak_ppm": [1.985, 1.955, 1.970], "evidence": "Three individually reviewed local maxima."},
            ],
        }
        self.native_mode = None
        self.readback_matches = True
        self.native_config = None

    @staticmethod
    def write_json(path, value):
        path.write_text(json.dumps(value), encoding="utf-8")

    def mock_native(self, script, out):
        self.native_config = json.loads(script.read_text(encoding="utf-8"))
        self.assertEqual(Path(self.native_config["input"]).parent, out)
        (out / "annotated.mnova").write_bytes(b"annotated project")
        (out / "annotated.pdf").write_bytes(b"annotated pdf")
        native = {
            "status": "annotated_requires_visual_review", "candidates": [],
            "page_count": 1 + len(self.native_config["report_pages"]) + len(self.native_config["candidates"]),
        }
        for item in self.native_config["candidates"]:
            source = Path(item["path"])
            identifier, count = item["candidate"], item["atom_count"]
            output = out / f"candidate-{identifier}-mnova.mol"
            if self.native_mode == "reorder" and identifier == 1:
                molecule = Chem.MolFromMolFile(str(source))
                Chem.MolToMolFile(Chem.RenumberAtoms(molecule, list(reversed(range(count)))), str(output))
            else:
                shutil.copyfile(source, output)
            numbers = [str(number) for number in range(1, count + 1)]
            if self.native_mode == "misnumber" and identifier == 1:
                numbers.reverse()
            native["candidates"].append({"candidate": identifier, "atom_count": count, "numbers": numbers})
        self.write_json(out / "native-result.json", native)

    def mock_readback(self, annotated, expected_series, verification):
        self.assertTrue(annotated.is_file())
        self.assertEqual(json.loads(expected_series.read_text()), self.series)
        self.assertTrue(verification.is_dir())
        native = json.loads((annotated.parent / "native-result.json").read_text())
        for item in self.native_config["candidates"]:
            name = f"candidate-{item['candidate']}-mnova.mol"
            shutil.copyfile(annotated.parent / name, verification / name)
        return {
            "matches": self.readback_matches, "project_unchanged": True,
            "native": {
                "candidates": native["candidates"],
                "molecule_count": len(self.native_config["candidates"]),
                "page_count": 1 + len(self.native_config["report_pages"]) + len(self.native_config["candidates"]),
            },
        }

    def run_report(self, analysis=None, out=None):
        with patch("chem_lab.numbering.numbered_structure"), patch.multiple(reports, SCRIPTS=self.scripts, mnova_run=self.mock_native, verify_project=self.mock_readback):
            return reports.report(self.job, self.analysis if analysis is None else analysis, self.out if out is None else out)

    def test_report_preserves_source_measures_areas_and_records_review(self):
        original = hash_tree(self.job)
        result = self.run_report()
        self.assertEqual(hash_tree(self.job), original)
        self.assertTrue(result["verification"]["matches"])
        self.assertEqual(result["candidate_count"], 2)
        self.assertEqual(result["analysis_status"], "reviewed")
        self.assertEqual(self.native_config["candidates"][0]["numbered_atoms"], [2])
        analysis = json.loads((self.out / "analysis.json").read_text())
        distances = analysis["multiplets"][0]["line_separations_hz"]
        self.assertEqual(len(distances), 2)
        for distance in distances:
            self.assertAlmostEqual(distance, 6.0)
        measured = json.loads((self.out / "measurements.json").read_text())
        self.assertAlmostEqual(measured["integrals"][0]["raw_area_intensity_ppm"], 0.04)
        self.assertEqual(measured["integrals"][0]["normalized_protons"], 2)
        self.assertIn("contradicted", (self.out / "report.md").read_text())
        for path in result["artifacts"].values():
            self.assertTrue(Path(path).is_file())
        with self.assertRaisesRegex(ValueError, "new or empty"):
            self.run_report()
        with self.assertRaisesRegex(ValueError, "outside"):
            self.run_report(out=self.job / "nested-report")

    def test_candidate_completeness_ids_and_evidence(self):
        for edit, message in (
            (lambda rows: rows.pop(), "exactly one assessment"),
            (lambda rows: rows[0].update(candidate=True), "existing 1-based"),
            (lambda rows: rows[1].update(candidate=1), "more than one"),
            (lambda rows: rows[0].update(support=[]), "needs support"),
            (lambda rows: rows[1].update(contradictions=[]), "needs contradictions"),
            (lambda rows: rows[1].update(conclusion="inconclusive"), "needs limitations"),
            (lambda rows: rows[0].update(contradictions=["Unresolved conflict"]), "unresolved contradictions"),
        ):
            with self.subTest(message=message):
                review = deepcopy(self.analysis)
                edit(review["candidate_assessments"])
                with self.assertRaisesRegex(ValueError, message):
                    self.run_report(review)
                self.assertFalse(self.out.exists())

    def test_quality_review_blocks_confident_consistency(self):
        review = deepcopy(self.analysis)
        review["quality_review"]["phase"] = "needs_review"
        with self.assertRaisesRegex(ValueError, "quality needs review"):
            self.run_report(review)
        review["candidate_assessments"][0]["conclusion"] = "inconclusive"
        self.assertEqual(self.run_report(review)["analysis_status"], "partial")

    def test_mapped_atoms_and_reviewed_lines_are_checked(self):
        for atom in (0, 4, True):
            review = deepcopy(self.analysis)
            review["regions"][0]["atoms"] = [atom]
            with self.subTest(atom=atom), self.assertRaisesRegex(ValueError, "unique 1-based atom"):
                self.run_report(review)
        for peaks, message in (
            ([1.97, 1.9701], "same measured line"),
            ([1.95 - 0.001], "outside region"),
            ([1.978], "no local maximum within one point"),
            ([True], "finite numbers"),
        ):
            review = deepcopy(self.analysis)
            review["multiplets"][0]["peak_ppm"] = peaks
            with self.subTest(peaks=peaks), self.assertRaisesRegex(ValueError, message):
                self.run_report(review)
        self.assertFalse(self.out.exists())

    def test_escaped_native_content_and_paginated_long_review(self):
        review = deepcopy(self.analysis)
        review["summary"] = '<img src="https://example.org/image"> ' + ("Long evidence statement. " * 200)
        result = self.run_report(review)
        pages = self.native_config["report_pages"]
        self.assertGreater(len(pages), 3)
        self.assertTrue(all(page.count("<p ") <= 24 for page in pages))
        self.assertIn("&lt;img", pages[0])
        self.assertNotIn("<img", "\n".join(pages))
        self.assertIn("Long evidence statement", Path(result["artifacts"]["report"]).read_text())

    def test_native_numbering_and_strict_series_readback_are_required(self):
        for mode, error in (("misnumber", "numbered atom list"), ("reorder", "changed graph atom numbering")):
            with self.subTest(mode=mode):
                self.native_mode = mode
                with self.assertRaisesRegex(ValueError, error):
                    self.run_report(out=self.root / mode)
        self.native_mode = None
        self.readback_matches = False
        with self.assertRaisesRegex(ValueError, "strict spectrum preservation"):
            self.run_report()
        self.assertFalse((self.out / "manifest.json").exists())


if __name__ == "__main__":
    unittest.main()
