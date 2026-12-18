"""Find the manuscript for the checks and prepare the PDF for the offline reader."""

import argparse
from http.client import HTTPException
from io import BytesIO
from pathlib import Path, PurePosixPath
import re
import sys
import tarfile
from tempfile import NamedTemporaryFile
from urllib.request import urlopen
import zlib


def download(url):
    # The paper and the source archive are each only a few MB.
    limit = 32 * 1024 * 1024
    with urlopen(url, timeout=30) as response:
        data = response.read(limit + 1)
    if len(data) > limit:
        raise ValueError(f"Oversized download from {url}")
    return data


def manuscript(data):
    # Read a single regular file. Never unpack archive paths onto disk.
    with tarfile.open(fileobj=BytesIO(data), mode="r:*") as archive:
        candidates = []
        for entry in archive:
            path = PurePosixPath(entry.name)
            if (entry.isfile() and path.name == "main.tex"
                    and not path.is_absolute() and ".." not in path.parts):
                candidates.append(entry)
        if len(candidates) != 1 or candidates[0].size > 8 * 1024 * 1024:
            raise ValueError("Expected one main.tex in the arXiv source archive")
        tex = archive.extractfile(candidates[0]).read()
    if r"\begin{document}" not in tex.decode("utf-8"):
        raise ValueError("Invalid main.tex in the arXiv source archive")
    return tex


def save(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, delete=False) as f:
        f.write(data)
    Path(f.name).replace(path)


def published_paper(root):
    identifier = (root / "arxiv-id.txt").read_text(encoding="utf-8").strip()
    if not identifier:
        raise ValueError("No sibling arxiv/main.tex and arxiv-id.txt is empty")
    if not re.fullmatch(r"[0-9]{4}\.[0-9]{5}(?:v[1-9][0-9]*)?", identifier):
        raise ValueError("Expected an arXiv ID such as YYMM.NNNNNv1 in arxiv-id.txt")
    cache = root / ".paper-cache" / identifier
    tex, pdf = cache / "main.tex", cache / "main.pdf"
    if not (tex.is_file() and pdf.is_file()):
        print(f"Downloading arXiv:{identifier} ...", flush=True)
        source = manuscript(download(f"https://arxiv.org/src/{identifier}"))
        document = download(f"https://arxiv.org/pdf/{identifier}")
        if not document.startswith(b"%PDF-") or b"%%EOF" not in document[-1024:]:
            raise ValueError("Invalid PDF from arXiv")
        save(pdf, document)
        save(tex, source)
    return tex


def resolve_paper(root: Path, override: Path | None = None, *, refresh_reader=True) -> Path | None:
    """Prefer an explicit source or sibling manuscript over the public release."""
    tex = override if override is not None else root.parent / "arxiv/main.tex"
    if override is None and not tex.is_file():
        try:
            tex = published_paper(root)
        except (OSError, ValueError, HTTPException, tarfile.TarError, EOFError, zlib.error) as error:
            print(f"Warning: {error}", file=sys.stderr)
            tex = None

    # Every linked document uses this stable path, regardless of the version.
    reader_pdf = root / ".paper-cache/main.pdf"
    if not refresh_reader and reader_pdf.exists():
        return tex
    try:
        if tex is not None and tex.with_suffix(".pdf").is_file():
            data = tex.with_suffix(".pdf").read_bytes()
            if not reader_pdf.is_file() or reader_pdf.read_bytes() != data:
                save(reader_pdf, data)
        else:
            reader_pdf.unlink(missing_ok=True)
    except OSError as error:
        print(f"Warning: could not prepare the reader PDF: {error}", file=sys.stderr)
    return tex


def paper_from_args(root: Path, description: str, *, refresh_reader=True) -> Path | None:
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--paper", type=Path, metavar="TEX",
                        help="Use a local main.tex and the main.pdf beside it.")
    args = parser.parse_args()
    if args.paper is not None and not args.paper.is_file():
        parser.error("The supplied --paper file does not exist.")
    return resolve_paper(root, args.paper, refresh_reader=refresh_reader)


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    paper = paper_from_args(root, __doc__)
    if paper is None:
        raise SystemExit("Manuscript unavailable.")
    print("Manuscript:", paper)
    if not (root / ".paper-cache/main.pdf").is_file():
        raise SystemExit("Source available, but missing PDF for the offline reader.")
    print("Open section5/Start-here.html to read offline.")
