"""Check the reader and equation index against the local or published paper."""
from pathlib import Path, PurePosixPath
from bs4 import BeautifulSoup
import sys
import re
import pymupdf

from equation_links import counts, md, html
from reader_files import reader_paths

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root))
from fetch_paper import paper_from_args

paper = paper_from_args(root, __doc__, refresh_reader=False)
reader_pdf = root / ".paper-cache/main.pdf"
if paper is None or not paper.with_suffix(".pdf").is_file() or not reader_pdf.is_file():
    raise SystemExit("Reader verification requires both main.tex and main.pdf.")
if reader_pdf.read_bytes() != paper.with_suffix(".pdf").read_bytes():
    raise SystemExit(f"Reader PDF differs from {paper.with_suffix('.pdf')}. "
                     "To refresh it, run fetch_paper.py with the same arguments.")
s = root/'section5'
parser = BeautifulSoup((s/'Start-here.html').read_bytes().decode(), 'html.parser')
keys = [e['id'] for e in parser.select('[id]')]
assert len(set(keys)) == len(keys)
links = parser.select('a[href]')
for el in links:
    target = el['href']
    if target.startswith('#'):
        assert target[1:] in keys, target
    elif not re.match(r'\w+:',target):
        assert (s/target.split('#')[0]).exists(),target
embedded = parser.select('[data-file]')
files = {e['data-file'] for e in embedded}
assert len(files) == len(embedded)
assert files == set(reader_paths(root))
for e in embedded:
    f = s/e['data-file']
    if f.suffix != '.md':
        assert e.pre.get_text().encode() == f.read_bytes(), f
assert (s/'Methods.md').read_text().split('## 8. Do other modes')[1] == (
    s/'Additional-modes.md').read_text().split('## 8. Do other modes')[1]
print(f"Verified {len(links)} reader links, {len(files)} embedded entries including "
      f"{sum(p.endswith('.py') for p in files)} byte-matched scripts, and identical part 8 in both guides.")

# Check the packaged equation index without requiring a build directory.
patterns = {"md": md, "html": html}
index = {key:(num,int(pg)) for num,pg,key in re.findall(
    r'\[([^\]]+)\]\(\.paper-cache/main\.pdf#page=(\d+)\) \| `([^`]+)`',
    (root/'Equations.md').read_text())}
pdf = pymupdf.open(reader_pdf)
tex = paper.read_text(encoding="utf-8")
# The paper gives some paths relative to a package or a subdirectory.
inventory = set()
for line in (root / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
    name = line.split("  ", 1)[1]
    path = PurePosixPath(name)
    if (root / path).is_file():
        inventory.update((path, *path.parents))
mentions = set()
for label in re.findall(r"\\texttt\{([^{}]+)\}", tex.replace(r"\_", "_")):
    if label.startswith("python "):
        label = label.split()[1]
    if (label.endswith((".py", ".md", ".txt", ".pdf", ".html", ".lean", ".csv"))
            or label in {"Stability12", "VolumeBarrier", "section5", "LowestBarrier", "survey"}):
        mentions.add(label)
for label in sorted(mentions):
    assert any(path.match(label) for path in inventory), label
print(f"Verified {len(mentions)} file and directory names cited in the paper.")

assert index and len(index) == (root/"Equations.md").read_text().count("#page=")
pages = ["".join(page.get_text().split()) for page in pdf]
for key, (number, pg) in index.items():
    assert r'\label{'+key+'}' in tex, key
    assert 1 <= pg <= len(pages) and f"({number})" in pages[pg-1], (key, pg)
tested = set()
for name, size in counts.items():
    f = root/name
    inp = f.read_text()
    found = list(patterns[f.suffix[1:]].finditer(inp))
    assert len(found) == size == inp.count(".paper-cache/main.pdf#page="),name
    for m in found:
        assert (f.parent/m["url"]).resolve() == reader_pdf
        key=m['key']
        assert index[key] == (m['num'],int(m['pg'])),key
        tested.add(key)
print(f"Verified {len(index)} index entries and {sum(counts.values())} references to {len(tested)} equations, "
      f"including {counts['section5/Start-here.html']} in the HTML.")
