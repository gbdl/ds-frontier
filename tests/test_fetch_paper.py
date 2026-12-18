"""Exercise manuscript discovery and downloads without contacting arXiv."""

from contextlib import redirect_stderr
import io
from pathlib import Path
import tarfile
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from urllib.error import URLError

from fetch_paper import resolve_paper


TEX = b"\\documentclass{article}\n\\begin{document}Hello\\end{document}\n"
PDF = b"%PDF-1.7\n%%EOF\n"


def source_archive(name="./foo/main.tex"):
    data = io.BytesIO()
    with tarfile.open(fileobj=data, mode="w:gz") as archive:
        for path, content in [(name, TEX), ("./foo/notes.txt", b"ignore me")]:
            entry = tarfile.TarInfo(path)
            entry.size = len(content)
            archive.addfile(entry, io.BytesIO(content))
    return data.getvalue()


class FetchPaperTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(TemporaryDirectory())) / "github"
        self.root.mkdir()
        self.id_file = self.root / "arxiv-id.txt"
        self.id_file.write_text("2612.01234v1\n")
        self.urlopen = self.enterContext(patch("fetch_paper.urlopen"))

    def serve(self, identifier, source, pdf):
        responses = {
            f"https://arxiv.org/src/{identifier}": source,
            f"https://arxiv.org/pdf/{identifier}": pdf,
        }
        self.urlopen.side_effect = lambda url, timeout: io.BytesIO(responses[url])

    def test_explicit_and_sibling_paths_take_precedence(self):
        sibling = self.root.parent / "arxiv" / "main.tex"
        sibling.parent.mkdir()
        sibling.write_bytes(TEX)
        override = self.root / "override.tex"
        override.write_bytes(TEX)
        self.assertEqual(resolve_paper(self.root, override), override)
        self.assertEqual(resolve_paper(self.root), sibling)
        self.urlopen.assert_not_called()

    def test_blank_id_stays_offline(self):
        self.id_file.write_text("\n")
        self.assert_download_failed()
        self.urlopen.assert_not_called()

    def test_bad_id_stays_offline(self):
        self.id_file.write_text("../other\n")
        self.assert_download_failed()
        self.urlopen.assert_not_called()

    def test_local_manuscript_replaces_cached_reader_pdf(self):
        self.serve("2612.01234v1", source_archive(), PDF)
        resolve_paper(self.root)
        reader_pdf = self.root / ".paper-cache/main.pdf"
        self.assertEqual(reader_pdf.read_bytes(), PDF)
        self.urlopen.reset_mock()
        sibling = self.root.parent / "arxiv/main.tex"
        sibling.parent.mkdir()
        sibling.write_bytes(TEX)
        self.assertEqual(resolve_paper(self.root), sibling)
        self.assertFalse(reader_pdf.exists())
        sibling.with_suffix(".pdf").write_bytes(b"local PDF")
        self.assertEqual(resolve_paper(self.root), sibling)
        self.assertEqual(reader_pdf.read_bytes(), b"local PDF")
        self.urlopen.assert_not_called()

    def test_download_once_per_version(self):
        for identifier in ("2612.01234v1", "2612.01234v2"):
            self.id_file.write_text(identifier + "\n")
            self.serve(identifier, source_archive(), PDF)
            cache = self.root / ".paper-cache" / identifier
            self.assertEqual(resolve_paper(self.root), cache / "main.tex")
            self.assertEqual((cache / "main.tex").read_bytes(), TEX)
            self.assertEqual((cache / "main.pdf").read_bytes(), PDF)
            self.assertFalse(list(cache.rglob("notes.txt")))
            self.urlopen.reset_mock()
            self.assertEqual(resolve_paper(self.root), cache / "main.tex")
            self.urlopen.assert_not_called()

    def assert_download_failed(self):
        with redirect_stderr(io.StringIO()) as stderr:
            self.assertIsNone(resolve_paper(self.root))
        self.assertTrue(stderr.getvalue().strip())

    def test_network_failure(self):
        self.urlopen.side_effect = URLError("offline")
        self.assert_download_failed()

    def test_invalid_downloads(self):
        for problem, source, pdf in [
            ("unsafe path", source_archive("../main.tex"), PDF),
            ("missing main.tex", source_archive("other.tex"), PDF),
            ("invalid archive", b"not an archive", PDF),
            ("invalid PDF", source_archive(), b"<html>error</html>"),
        ]:
            with self.subTest(problem=problem):
                self.serve("2612.01234v1", source, pdf)
                self.assert_download_failed()

    def test_verify_preserves_existing_pdf(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            paper = root / "main.tex"
            paper.write_bytes(TEX)
            paper.with_suffix(".pdf").write_bytes(PDF)
            reader = root / ".paper-cache/main.pdf"
            resolve_paper(root, paper, refresh_reader=False)
            self.assertEqual(reader.read_bytes(), PDF)
            reader.write_bytes(b"stale")
            resolve_paper(root, paper, refresh_reader=False)
            self.assertEqual(reader.read_bytes(), b"stale")
            resolve_paper(root, paper)
            self.assertEqual(reader.read_bytes(), PDF)
