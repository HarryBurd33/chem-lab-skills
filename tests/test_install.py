import contextlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

from scripts import install_local as installer


class InstallTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name).resolve()
        self.project = self.directory / "project"
        self.runtime = self.directory / "runtime-parent/chem-lab"
        self.skills = self.directory / "skills-parent"
        for relative in (
            "pyproject.toml", "LICENSE", "THIRD_PARTY.md", "chem_lab/cli.py",
            "chem_lab/scripts/test.qs", "scratch/private-data", "handoff/private.md",
            "chem_lab/__pycache__/private.pyc", "chem_lab/scripts/unrelated.zip",
            "skills/unrelated/SKILL.md",
        ):
            self.write_project(relative, relative)
        for name in installer.SKILLS:
            for relative in ("SKILL.md", "scripts/chem-lab", "references/contract.md", "private.zip"):
                self.write_project(f"skills/{name}/{relative}", relative)

    def write_project(self, relative, contents):
        path = self.project / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(contents, encoding="utf-8")

    def plan(self):
        return installer.make_plan(self.project, self.runtime, self.skills, sys.executable, None, False)[0]

    def apply(self):
        return installer.apply_install(self.project, self.runtime, self.skills, sys.executable, None, False)

    def mock_runtime(self, payload, build, python, wheelhouse, offline):
        executable = payload / ".venv/bin/python"
        executable.parent.mkdir(parents=True)
        executable.symlink_to(Path(sys.executable))

    def test_cli_dry_run_lists_only_package_sources_without_writing(self):
        args = ["--runtime-root", str(self.runtime), "--skills-root", str(self.skills)]
        stream = io.StringIO()
        with patch.object(installer, "PROJECT", self.project), contextlib.redirect_stdout(stream):
            self.assertEqual(installer.main(args), 0)
        result = json.loads(stream.getvalue())
        self.assertEqual(result["status"], "plan")
        self.assertEqual([item["action"] for item in result["components"]], ["install"] * 3)
        files = [path for item in result["components"] for path in item["source_files"]]
        self.assertIn("chem_lab/scripts/test.qs", files)
        self.assertIn("references/contract.md", files)
        self.assertFalse(any("private" in path or "unrelated" in path for path in files))
        self.assertFalse(self.runtime.parent.exists())
        self.assertFalse(self.skills.exists())

    def test_unowned_or_symbolic_link_destination_blocks_before_build(self):
        unowned = self.skills / installer.SKILLS[1]
        unowned.mkdir(parents=True)
        unrelated = unowned / "SKILL.md"
        unrelated.write_text("my own skill", encoding="utf-8")
        with patch.object(installer, "_prepare_runtime") as prepare:
            self.assertEqual(self.plan()["components"][2]["action"], "conflict")
            with self.assertRaisesRegex(ValueError, "without a matching ownership"):
                self.apply()
            prepare.assert_not_called()
        self.assertFalse(self.runtime.exists())
        self.assertEqual(unrelated.read_text(encoding="utf-8"), "my own skill")
        self.runtime.symlink_to(unowned)
        with self.assertRaisesRegex(ValueError, "disjoint"):
            self.plan()
        self.assertTrue(self.runtime.is_symlink())

    def test_package_install_update_and_customized_file_preservation(self):
        with patch.object(installer, "_prepare_runtime", self.mock_runtime), patch.object(installer, "_verify_runtime"):
            self.assertEqual(self.apply()["status"], "installed")
            self.assertEqual([item["action"] for item in self.plan()["components"]], ["replace"] * 3)
            self.assertFalse((self.runtime / "scratch").exists())
            self.assertFalse((self.skills / "unrelated").exists())
            self.assertTrue((self.runtime / ".venv/bin/python").is_symlink())
            cache = self.runtime / "chem_lab/__pycache__"
            cache.mkdir()
            (cache / "cli.cpython-313.pyc").write_bytes(b"transient cache")
            self.assertEqual(self.plan()["components"][0]["action"], "replace")
            custom_in_cache = cache / "notes.txt"
            custom_in_cache.write_text("local content", encoding="utf-8")
            self.assertEqual(self.plan()["components"][0]["action"], "conflict")
            custom_in_cache.unlink()
            self.write_project("chem_lab/cli.py", "updated runtime source")
            self.assertEqual(self.apply()["status"], "installed")
            self.assertEqual((self.runtime / "chem_lab/cli.py").read_text(), "updated runtime source")
            custom = self.skills / "chemdraw-lab/SKILL.md"
            custom.write_text("local customization", encoding="utf-8")
            self.write_project("chem_lab/cli.py", "uninstalled source")
            self.assertIn("SKILL.md", self.plan()["components"][1]["reason"])
            with self.assertRaisesRegex(ValueError, "Installed files have changed"):
                self.apply()
            self.assertEqual(custom.read_text(encoding="utf-8"), "local customization")
            self.assertEqual((self.runtime / "chem_lab/cli.py").read_text(), "updated runtime source")

    def test_failed_build_and_post_move_check_preserve_existing_install(self):
        with patch.object(installer, "_prepare_runtime", self.mock_runtime), patch.object(installer, "_verify_runtime"):
            self.apply()
        existing_skill = self.skills / "chemdraw-lab/SKILL.md"
        previous = (self.runtime / "chem_lab/cli.py").read_bytes(), existing_skill.read_bytes()
        self.write_project("chem_lab/cli.py", "pending runtime update")
        self.write_project("skills/chemdraw-lab/SKILL.md", "pending skill update")
        with patch.object(installer, "_prepare_runtime", side_effect=ValueError("build failed")):
            with self.assertRaisesRegex(ValueError, "build failed"):
                self.apply()
        with patch.object(installer, "_prepare_runtime", self.mock_runtime):
            with patch.object(installer, "_verify_runtime", side_effect=ValueError("post-move check failed")):
                with self.assertRaisesRegex(ValueError, "post-move check failed"):
                    self.apply()
        self.assertEqual(((self.runtime / "chem_lab/cli.py").read_bytes(), existing_skill.read_bytes()), previous)
        self.assertEqual([item["action"] for item in self.plan()["components"]], ["replace"] * 3)
        self.assertFalse(list(self.runtime.parent.glob("*.backup-*")))
        self.assertFalse(list(self.skills.glob("*.backup-*")))


if __name__ == "__main__":
    unittest.main()
