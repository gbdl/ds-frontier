"""Check which local files can enter the offline reader."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from tools.reader_files import reader_paths


class ReaderInventoryTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(TemporaryDirectory()))
        self.section = self.root / "section5"
        self.section.mkdir()
        (self.section / "run.py").write_text("print(1)\n")

    def manifest(self, *names):
        (self.root / "SHA256SUMS").write_text(
            "".join("0" * 64 + "  " + name + "\n" for name in names)
        )

    def test_only_distributed_sources(self):
        self.manifest("section5/run.py", "section5/Start-here.html", "tools/test.py")
        (self.section / ".venv").mkdir()
        (self.section / ".venv/python.py").touch()
        (self.section / "local.md").touch()
        self.assertEqual(reader_paths(self.root), ["run.py"])

    def test_missing_source(self):
        self.manifest("section5/run.py", "section5/missing.py")
        with self.assertRaises(FileNotFoundError):
            reader_paths(self.root)

    def test_invalid_source(self):
        for name in ["../other.py", ".venv/package.py", "run.py"]:
            with self.subTest(name=name), self.assertRaises(ValueError):
                self.manifest("section5/run.py", "section5/" + name)
                reader_paths(self.root)
