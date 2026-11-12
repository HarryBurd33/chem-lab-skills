import csv
import json
import tempfile
import unittest
from pathlib import Path
from xml.etree import ElementTree as ET

from rdkit import Chem
from rdkit.Chem import rdDepictor

from chem_lab import structures, tlc


class StructureTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name)

    def test_graph_roundtrip_keeps_stereo_charge_isotope_and_fragments(self):
        smiles = "[13CH3][C@@H](F)O.F/C=C/F.[Na+].[Cl-]"
        prepared = structures.prepare(smiles, self.directory, "Reference sample")
        mol_path = Path(prepared["input_mol"])
        expected = json.loads(Path(prepared["expected_json"]).read_text(encoding="utf-8"))
        self.assertEqual(expected["smiles"], smiles)
        self.assertEqual(expected["title"], "Reference sample")
        self.assertEqual(expected["fragment_count"], 4)
        self.assertEqual(expected["formal_charge"], 0)
        self.assertEqual(mol_path.read_text(encoding="utf-8").splitlines()[0], "Reference sample")
        self.assertTrue(structures.validate_roundtrip(smiles, mol_path)["matches"])
        for different in (
            smiles.replace("@@", "@"),
            smiles.replace("13CH3", "CH3"),
            smiles.replace("F/C=C/F", "F/C=C\\F"),
            smiles.replace(".[Cl-]", ""),
            smiles.replace("[Cl-]", "Cl"),
        ):
            with self.subTest(different=different):
                result = structures.validate_roundtrip(different, mol_path)
                self.assertFalse(result["matches"])
                self.assertNotEqual(result["expected"]["canonical_smiles"], result["actual"]["canonical_smiles"])

    def test_unsupported_or_unassigned_input_fails_before_artifacts(self):
        for smiles, message in (
            ("", "nonempty"),
            ("N->[Cu+2]", "Unsupported bond type"),
            ("F[C@H](Cl)Br |&1:1|", "enhanced stereo"),
            ("C[C@](F)(F)Br", "could not preserve"),
            ("[*]CC", "wildcard"),
        ):
            with self.subTest(smiles=smiles):
                with self.assertRaisesRegex(ValueError, message):
                    structures.prepare(smiles, self.directory)
        self.assertEqual(list(self.directory.iterdir()), [])

    def test_existing_output_preserved_when_prepare_fails(self):
        expected = self.directory / "expected.json"
        expected.write_text("keep", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "Could not write"):
            structures.prepare("CCO", self.directory)
        self.assertEqual(list(self.directory.iterdir()), [expected])
        self.assertEqual(expected.read_text(encoding="utf-8"), "keep")

    def test_explicit_stereo_uses_the_absolute_chiral_flag(self):
        smiles = "F[C@H](Cl)Br"
        result = structures.prepare(smiles, self.directory)
        source = Chem.MolFromMolFile(result["input_mol"])
        self.assertEqual(source.GetIntProp("_MolFileChiralFlag"), 1)

    def test_native_absolute_stereo_group_accepted_but_relative_groups_rejected(self):
        smiles = "F[C@H](Cl)Br"
        path = self.directory / "reopened.mol"
        for annotation, collection, acceptable in (
            ("a:1", "STEABS", True),
            ("&1:1", "STERAC1", False),
            ("o1:1", "STEREL1", False),
        ):
            with self.subTest(annotation=annotation):
                mol = Chem.MolFromSmiles(f"{smiles} |{annotation}|")
                rdDepictor.Compute2DCoords(mol)
                exported = Chem.MolToMolBlock(mol, forceV3000=True)
                self.assertIn(f"MDLV30/{collection}", exported)
                path.write_text(exported, encoding="utf-8")
                if acceptable:
                    self.assertTrue(structures.validate_roundtrip(smiles, path)["matches"])
                else:
                    with self.assertRaisesRegex(ValueError, "Relative/enhanced stereo groups"):
                        structures.validate_roundtrip(smiles, path)


class TLCTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name)

    def test_native_two_lane_plate_keeps_positions_style_and_annotations(self):
        spec = {
            "title": "Silica & hexanes",
            "source": {"kind": "photo", "path": "/reviewed/plate.jpg"},
            "lanes": [
                {"label": "Sample A", "spots": [
                    {"rf": 0, "tail_pt": 2},
                    {"layout_fraction": 0.65, "center": [12, 7], "style": "outline", "note": "Faint upper spot"},
                ]},
                {"label": "Sample B", "spots": [
                    {"baseline": [1, 2], "front": [7, 10], "center": [5, 4],
                     "height_pt": 6, "uncertainty": "Diffuse center"},
                ]},
            ],
        }
        report = tlc.prepare(spec, self.directory)
        self.assertEqual(report["source"], spec["source"])
        self.assertEqual(report["spot_count"], 3)
        self.assertEqual(report["lane_count"], 2)
        measured, qualitative, tilted = report["spots"]
        self.assertEqual(measured["rf"], 0)
        self.assertIsNone(qualitative["rf"])
        self.assertEqual(qualitative["layout_fraction"], 0.65)
        self.assertEqual(qualitative["center"], [12, 7])
        self.assertAlmostEqual(tilted["rf"], 0.4)
        self.assertEqual(tilted["rf_method"], "projected")

        root = ET.parse(report["input_cdxml"]).getroot()
        page = root.find("page")
        plate = page.find("tlcplate")
        self.assertEqual(plate.attrib["TopLeft"], "40 40")
        self.assertEqual(plate.attrib["BottomRight"], "240 260")
        self.assertEqual(plate.attrib["OriginFraction"], "0.1")
        self.assertEqual(plate.attrib["SolventFrontFraction"], "0.1")
        lane_a, lane_b = plate.findall("tlclane")
        origin, visual = lane_a.findall("tlcspot")
        self.assertEqual(origin.attrib["Rf"], "0")
        self.assertEqual(origin.attrib["ShowRf"], "yes")
        self.assertEqual(origin.attrib["Width"], "524288")
        self.assertEqual(origin.attrib["Height"], "327680")
        self.assertEqual(origin.attrib["Tail"], "131072")
        self.assertEqual(origin.attrib["CurveType"], "128")
        self.assertEqual(visual.attrib["Rf"], "0.65")
        self.assertEqual(visual.attrib["ShowRf"], "no")
        self.assertEqual(visual.attrib["CurveType"], "0")
        second = lane_b.find("tlcspot")
        self.assertAlmostEqual(float(second.attrib["Rf"]), 0.4)
        self.assertEqual(second.attrib["Height"], "393216")
        captions = {caption.findtext("s"): caption.attrib["p"] for caption in page.findall("t")}
        self.assertEqual(captions["Sample A"], "92.5 275")
        self.assertEqual(captions["Sample B"], "187.5 275")
        self.assertIn("Silica & hexanes", captions)
        self.assertIn("Sample A, spot 2: Faint upper spot", captions)
        ids = [element.attrib["id"] for element in root.iter() if "id" in element.attrib]
        self.assertEqual(len(ids), len(set(ids)))

        rows = json.loads(Path(report["spots_json"]).read_text(encoding="utf-8"))["spots"]
        self.assertIsNone(rows[1]["rf"])
        with Path(report["spots_csv"]).open(newline="", encoding="utf-8") as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(rows[0]["rf"], "0.0")
        self.assertEqual(rows[1]["rf"], "")
        self.assertEqual(rows[1]["rf_method"], "unmeasured")
        self.assertEqual(rows[2]["uncertainty"], "Diffuse center")

    def test_projected_endpoints_are_valid(self):
        baseline, front = [1.5, -3], [7.123, 12.42]
        spec = {"lanes": [{"label": "Endpoints", "spots": [
            {"baseline": baseline, "front": front, "center": baseline},
            {"baseline": baseline, "front": front, "center": front},
        ]}]}
        report = tlc.prepare(spec, self.directory)
        self.assertEqual([row["rf"] for row in report["spots"]], [0, 1])

    def test_rejects_ambiguous_or_malformed_spots(self):
        cases = [
            ({"rf": 0.1, "center": [1, 2]}, "both rf and coordinates"),
            ({"rf": True}, "finite number"),
            ({"rf": float("nan")}, "finite number"),
            ({"rf": -0.001}, "between 0 and 1"),
            ({"rf": 0.2, "layout_fraction": 0.3}, "only for spots without"),
            ({"baseline": [1, 2], "front": [1, 2], "center": [1, 2]}, "zero-length"),
            ({"baseline": [1, 2], "front": [1, 3], "center": [1, 4]}, "between 0 and 1"),
            ({"front": [1, 2], "center": [1, 2]}, "requires layout_fraction"),
            ({"layout_fraction": 0.3}, "descriptive note"),
            ({"rf": 0.2, "tail_pt": -1}, "representable range"),
            ({"rf": 0.2, "width_pt": 0}, "representable range"),
            ({"rf": 0.2, "style": "thin"}, "filled or outline"),
        ]
        for spot, message in cases:
            with self.subTest(spot=spot):
                spec = {"lanes": [{"label": "Sample", "spots": [spot]}]}
                with self.assertRaisesRegex(ValueError, message):
                    tlc.prepare(spec, self.directory)
                self.assertEqual(list(self.directory.iterdir()), [])


if __name__ == "__main__":
    unittest.main()
