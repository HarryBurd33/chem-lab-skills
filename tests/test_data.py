from contextlib import redirect_stderr
import hashlib
import io
import json
import shutil
import stat
import struct
import tempfile
import unittest
import warnings
import zipfile
from pathlib import Path
from unittest.mock import patch

from chem_lab.cli import main
from chem_lab.data import extract_archive, hash_tree, inspect_bruker, metadata_conflicts


def acqus(nucleus="1H", parmode=0):
    return (
        f"##$NUC1= <{nucleus}>\n"
        "##$SOLVENT= <CDCl3>\n"
        "##$SFO1= 300.13185\n"
        "##$SW_h= 6009.61538\n"
        "##$TD= 32\n"
        "##$NS= 16\n"
        f"##$PARMODE= {parmode}\n"
    )


class DatasetTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def make_zip(self, entries):
        archive = self.root / "input.zip"
        with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as destination:
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", message="Duplicate name:", category=UserWarning)
                for name, content in entries:
                    destination.writestr(name, content)
        return archive

    def test_extract_preserves_layout_source_and_metadata(self):
        archive = self.make_zip([
            ("sample/10/acqus", acqus()),
            ("sample/10/", b""),
            ("sample/10/fid", bytes(range(128))),
            ("sample/10/pdata/1/1r", b"processed companion"),
            ("sample/.DS_Store", b"ignored"),
            ("__MACOSX/sample/10/._fid", b"ignored"),
        ])
        before = archive.read_bytes()
        target = self.root / "data"
        target.mkdir()
        result = extract_archive(archive, target)
        self.assertEqual(result["source_sha256"], hashlib.sha256(before).hexdigest())
        self.assertEqual(archive.read_bytes(), before)
        self.assertEqual(result["files"], ["sample/10/acqus", "sample/10/fid", "sample/10/pdata/1/1r"])
        self.assertEqual(result["skipped"], ["__MACOSX/sample/10/._fid", "sample/.DS_Store"])
        self.assertEqual((target / "sample/10/fid").read_bytes(), bytes(range(128)))

        report = inspect_bruker(target)
        self.assertEqual(report["format"], "bruker")
        self.assertEqual(report["detected_nuclei"], ["1H"])
        self.assertEqual(report["missing_companion"], ["13C"])
        experiment, = report["experiments"]
        self.assertEqual(experiment["path"], "sample/10")
        self.assertEqual(experiment["status"], "raw_1d")
        self.assertEqual(experiment["dimensionality"], 1)
        self.assertEqual(experiment["parmode"], 0)
        self.assertEqual(experiment["nucleus"], "1H")
        self.assertEqual(experiment["solvent"], "CDCl3")
        self.assertEqual(experiment["frequency_mhz"], 300.13185)
        self.assertEqual(experiment["spectral_width_hz"], 6009.61538)
        self.assertEqual(experiment["points"], 32)
        self.assertEqual(experiment["scans"], 16)
        self.assertEqual(experiment["raw_parameters"]["PARMODE"], "0")
        self.assertEqual(experiment["issues"], [])
        self.assertEqual(metadata_conflicts(report, solvent=" cdcl3 ", nucleus="H1"), [])
        self.assertEqual(metadata_conflicts(report, solvent="DMSO-d6"), [
            {"path": "sample/10", "field": "solvent", "recorded": "CDCl3", "supplied": "DMSO-d6"},
        ])

    def test_rejects_paths_and_collisions_before_commit(self):
        attempts = [
            ("../outside", "Unsafe ZIP member path"),
            ("/outside", "Unsafe ZIP member path"),
            ("C:/outside", "Unsafe ZIP member path"),
            ("sample\\outside", "Unsafe ZIP member path"),
            ("sample//fid", "Unsafe ZIP member path"),
            ("SAMPLE/other", "ZIP path collision"),
            ("sample", "ZIP path collision"),
            ("sample/fid", "ZIP path collision"),
            ("sample/fid/subfile", "ZIP path collision"),
        ]
        for bad_path, message in attempts:
            with self.subTest(bad_path=bad_path):
                archive = self.make_zip([("sample/fid", b"valid"), (bad_path, b"invalid")])
                target = self.root / "dataset"
                with self.assertRaisesRegex(ValueError, message):
                    extract_archive(archive, target)
                self.assertFalse(target.exists())
                self.assertEqual(list(self.root.iterdir()), [archive])

    def test_rejects_symlinks_and_size_limits(self):
        link = zipfile.ZipInfo("sample/link")
        link.create_system = 3
        link.external_attr = (stat.S_IFLNK | 0o777) << 16
        archive = self.make_zip([(link, b"../fid")])
        target = self.root / "dataset"
        with self.assertRaisesRegex(ValueError, "regular file or directory"):
            extract_archive(archive, target)
        archive = self.make_zip([("sample/fid", b"123"), ("sample/acqus", b"abc")])
        with patch("chem_lab.data._MAX_MEMBER_BYTES", 2):
            with self.assertRaisesRegex(ValueError, "member exceeds"):
                extract_archive(archive, target)
        with patch("chem_lab.data._MAX_UNCOMPRESSED_BYTES", 5):
            with self.assertRaisesRegex(ValueError, "uncompressed bytes"):
                extract_archive(archive, target)
        with patch("chem_lab.data._MAX_MEMBERS", 1):
            with self.assertRaisesRegex(ValueError, "more than 1 entries"):
                extract_archive(archive, target)
        self.assertFalse(target.exists())

    def test_rejects_encryption_and_leaves_nonempty_destination_intact(self):
        archive = self.make_zip([("sample/fid", b"abc")])
        encrypted = bytearray(archive.read_bytes())
        local_header = encrypted.index(b"PK\x03\x04")
        central_header = encrypted.index(b"PK\x01\x02")
        struct.pack_into("<H", encrypted, local_header + 6, 1)
        struct.pack_into("<H", encrypted, central_header + 8, 1)
        archive.write_bytes(encrypted)
        target = self.root / "data"
        with self.assertRaisesRegex(ValueError, "Encrypted ZIP member"):
            extract_archive(archive, target)
        self.assertFalse(target.exists())
        target.mkdir()
        sentinel = target / "keep.txt"
        sentinel.write_text("keep")
        with self.assertRaisesRegex(ValueError, "new or empty directory"):
            extract_archive(archive, target)
        self.assertEqual(list(target.iterdir()), [sentinel])
        self.assertEqual(sentinel.read_text(), "keep")

    def test_failed_unpack_preserves_existing_empty_directory(self):
        archive = self.root / "input.zip"
        with zipfile.ZipFile(archive, "w") as destination:
            destination.writestr("sample/acqus", acqus())
            destination.writestr("sample/fid", b"broken_payload", compress_type=zipfile.ZIP_STORED)
        archive.write_bytes(archive.read_bytes().replace(b"broken_payload", b"damaged_paylod"))
        target = self.root / "data"
        target.mkdir()
        inode = target.stat().st_ino
        with self.assertRaisesRegex(ValueError, "Bad CRC"):
            extract_archive(archive, target)
        self.assertEqual(target.stat().st_ino, inode)
        self.assertEqual(list(target.iterdir()), [])
        self.assertFalse(list(self.root.glob(".chem-lab-*")))

    def test_corrupted_deflate_reports_an_extraction_error(self):
        archive = self.make_zip([("sample/fid", bytes(range(128)))])
        corrupted = bytearray(archive.read_bytes())
        filename_size, extra_size = struct.unpack_from("<HH", corrupted, 26)
        corrupted[30 + filename_size + extra_size] = 0x07  # Reserved DEFLATE block type.
        archive.write_bytes(corrupted)
        target = self.root / "dataset"
        with self.assertRaisesRegex(ValueError, "Could not extract ZIP"):
            extract_archive(archive, target)
        self.assertFalse(target.exists())

    def test_unsupported_dimensions_unknown_and_incomplete(self):
        root = self.root / "data"
        root.mkdir()
        (root / "spectrum.dx").touch()
        unknown = inspect_bruker(root)
        self.assertEqual(unknown["format"], "unknown")
        self.assertEqual(unknown["experiments"], [])
        self.assertEqual(unknown["detected_nuclei"], [])

        for name, metadata, raw in [
            ("1", acqus(nucleus="13C"), "fid"),
            ("2", acqus(parmode=1), "ser"),
            ("3", acqus(parmode=0), "ser"),
            ("4", acqus(nucleus="31P"), "fid"),
            ("5", acqus() + "##$PARMODE= 2\n", "fid"),
            ("6", acqus().replace("##$PARMODE= 0\n", ""), "fid"),
            ("7", acqus(), None),
        ]:
            experiment = root / name
            experiment.mkdir()
            (experiment / "acqus").write_text(metadata)
            if raw is not None:
                (experiment / raw).write_bytes(b"raw data")
        report = inspect_bruker(root)
        self.assertEqual(report["detected_nuclei"], ["13C"])
        self.assertEqual(report["missing_companion"], ["1H"])
        self.assertEqual([item["status"] for item in report["experiments"]], [
            "raw_1d", "unsupported_2d", "unsupported_2d", "unsupported_nucleus",
            "incomplete", "incomplete", "incomplete",
        ])
        conflict = report["experiments"][4]
        self.assertIsNone(conflict["parmode"])
        self.assertEqual(conflict["raw_parameters"]["PARMODE"], ["0", "2"])

    def test_raw_1d_requires_valid_axis_and_rejects_invalid_recorded_scans(self):
        (self.root / "fid").write_bytes(bytes(128))
        path = self.root / "acqus"
        for key, values in (
            ("SFO1", (None, "0", "-300", "NaN", "inf")),
            ("SW_h", (None, "0", "-10", "NaN", "inf")),
            ("TD", (None, "0", "-32", "32.5")),
            ("PARMODE", (None, "-1", "0.5")),
            ("NS", ("0", "-16", "16.5")),
        ):
            for value in values:
                with self.subTest(key=key, value=value):
                    parameter = f"##${key}="
                    lines = [line for line in acqus().splitlines() if not line.startswith(parameter)]
                    if value is not None:
                        lines.append(f"{parameter} {value}")
                    path.write_text("\n".join(lines))
                    report = inspect_bruker(self.root)
                    experiment, = report["experiments"]
                    self.assertEqual(experiment["status"], "incomplete")
                    self.assertTrue(any(key in issue for issue in experiment["issues"]))
                    self.assertEqual(report["detected_nuclei"], [])
        path.write_text(acqus().replace("##$NS= 16\n", "").replace("##$SOLVENT= <CDCl3>\n", ""))
        experiment, = inspect_bruker(self.root)["experiments"]
        self.assertEqual(experiment["status"], "raw_1d")
        self.assertIsNone(experiment["scans"])
        self.assertIsNone(experiment["solvent"])

    def test_recorded_raw_word_size_rejects_truncated_or_partial_words_but_allows_padding(self):
        metadata = self.root / "acqus"
        fid = self.root / "fid"
        for data_type, size, word_size, status in (
            (0, 124, 4, "incomplete"),
            (0, 130, 4, "incomplete"),
            (0, 128, 4, "raw_1d"),
            (0, 1024, 4, "raw_1d"),
            (2, 128, 8, "incomplete"),
            (2, 256, 8, "raw_1d"),
            (1, 256, None, "incomplete"),
        ):
            with self.subTest(data_type=data_type, size=size):
                metadata.write_text(acqus() + f"##$DTYPA= {data_type}\n")
                fid.write_bytes(bytes(size))
                experiment, = inspect_bruker(self.root)["experiments"]
                self.assertEqual(experiment["data_word_bytes"], word_size)
                self.assertEqual(experiment["fid_bytes"], size)
                self.assertEqual(experiment["status"], status)
                if status == "incomplete":
                    self.assertTrue(any("DTYPA" in issue for issue in experiment["issues"]))

    def cli_failure(self, arguments):
        error = io.StringIO()
        with patch("sys.argv", ["chem-lab", *arguments]), redirect_stderr(error):
            with self.assertRaises(SystemExit) as caught:
                main()
        self.assertEqual(caught.exception.code, 2)
        return json.loads(error.getvalue())

    def test_cli_rejects_nested_run_and_report_outputs_before_writing(self):
        source = self.root / "source"
        source.mkdir()
        (source / "acqus").write_text(acqus())
        (source / "fid").write_bytes(bytes(128))
        analysis = self.root / "analysis.json"
        analysis.write_text("{}")
        alias = self.root / "alias"
        alias.symlink_to(source, target_is_directory=True)
        before = hash_tree(source)
        for target in (source, source / "subdir/run", alias / "subdir/run"):
            for arguments in (
                ["nmr", "run", "--input", str(source)],
                ["nmr", "report", "--job", str(source), "--analysis", str(analysis)],
            ):
                with self.subTest(target=target, arguments=arguments):
                    result = self.cli_failure(arguments + ["--out", str(target)])
                    self.assertIn("outside the source", result["error"])
                    self.assertIsNone(result["job"])
                    self.assertEqual(hash_tree(source), before)

    def test_cli_rejects_missing_or_symbolic_link_sources_before_writing(self):
        source = self.root / "source"
        source.mkdir()
        alias = self.root / "alias"
        alias.symlink_to(source, target_is_directory=True)
        analysis = self.root / "analysis.json"
        analysis.write_text("{}")
        output = self.root / "outside/unused"
        for path, message in ((alias, "symbolic link"), (self.root / "missing", "Input must be")):
            for arguments in (
                ["nmr", "run", "--input", str(path)],
                ["nmr", "report", "--job", str(path), "--analysis", str(analysis)],
            ):
                with self.subTest(path=path, arguments=arguments):
                    result = self.cli_failure(arguments + ["--out", str(output)])
                    self.assertIn(message, result["error"])
                    self.assertIsNone(result["job"])
                    self.assertFalse(output.parent.exists())

    def test_hash_tree_is_stable_across_directory_copies(self):
        root = self.root / "raw"
        (root / "sample").mkdir(parents=True)
        fid = root / "sample/fid"
        fid.write_bytes(b"data")
        copy = self.root / "copy"
        shutil.copytree(root, copy)
        before = hash_tree(root)
        self.assertEqual(before["sha256"], hash_tree(copy)["sha256"])
        self.assertEqual(before["files"][0]["sha256"], hashlib.sha256(b"data").hexdigest())
        (copy / "sample/fid").write_bytes(b"changed")
        self.assertNotEqual(before["sha256"], hash_tree(copy)["sha256"])
        (root / "link").symlink_to(fid)
        with self.assertRaisesRegex(ValueError, "non-regular file"):
            hash_tree(root)


if __name__ == "__main__":
    unittest.main()
