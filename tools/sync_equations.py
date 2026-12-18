"""Check the reader against a fresh LaTeX build. Use --write to refresh links."""
from pathlib import Path
import argparse
import re

from pymupdf import open as open_pdf

from equation_links import counts, html, md

root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("aux", type=Path, help="main.aux beside the freshly compiled main.pdf")
parser.add_argument("--write", action="store_true", help="refresh generated numbers and pages")
args = parser.parse_args()
equations = {}
for line in args.aux.read_text().splitlines():
    match = re.match(r'\\newlabel\{([^}]+)\}\{\{([^}]+)\}\{[^}]+\}.*\{(equation\.[^}]+)\}\{.*\}\}', line)
    if match:
        key, number, anchor = match.groups()
        if key in equations:
            raise SystemExit(f"Duplicate equation label {key}")
        equations[key] = (number, anchor)
pdf = open_pdf(str(args.aux.with_suffix('.pdf')))
destinations = pdf.resolve_names()
pending = {}
seen = set()
for filename, expected in counts.items():
    file = root / filename
    source = file.read_text()
    def update(match):
        key = match['key']
        if key not in equations:
            raise SystemExit(f"Missing equation label {key} in {args.aux}")
        number, anchor = equations[key]
        if anchor not in destinations:
            raise SystemExit(f"Missing PDF destination for {key}")
        page = destinations[anchor]['page']
        if key not in seen:
            if f'({number})' not in ''.join(pdf[page].get_text().split()):
                raise SystemExit(f"Missing printed equation {number} on PDF page {page+1}")
            seen.add(key)
        if match['url'] != '../' * (len(Path(filename).parts) - 1) + '.paper-cache/main.pdf':
            raise SystemExit(f"Incorrect relative PDF path in {filename}")
        s = match[0]
        for field,new in sorted([('num',number),('pg',str(page+1))],
                                key=lambda pair: match.start(pair[0]),reverse=True):
            start,end = match.span(field)
            s = s[:start-match.start()] + new + s[end-match.start():]
        return s
    pattern = html if file.suffix == '.html' else md
    text,n = pattern.subn(update,source)
    if n != expected or n != source.count('.paper-cache/main.pdf#page='):
        raise SystemExit(f"Unexpected link inventory in {filename}. Check the reference counts.")
    if text != source:
        pending[file] = text
# Keep the full label index and the reader in the same manuscript build.
printed = dict(re.findall(r'^\\newlabel\{([^}]+)\}\{\{[^}]+\}\{([^}]+)\}', args.aux.read_text(), re.M))
def order(key):
    return [int(v) if v.isdigit() else v for v in re.split(r'(\d+)', equations[key][0])]
lines = ["# Paper equations", "",
         "In the combined paper and supplements ZIP, PDF links work offline as soon as you extract the full archive. For the standalone repository, run `python fetch_paper.py` from its root to enable local PDF links. Printed page numbers may differ from PDF page numbers.", "",
         "| Equation | LaTeX label | Printed page |", "|---|---|---:|"]
for key in sorted(equations, key=order):
    number, anchor = equations[key]
    page = destinations[anchor]['page']
    if f'({number})' not in ''.join(pdf[page].get_text().split()):
        raise SystemExit(f"Missing equation {number} on PDF page {page+1}")
    lines.append(f'| [{number}](.paper-cache/main.pdf#page={page+1}) | `{key}` | {printed[key]} |')
index = root / 'Equations.md'
updated = '\n'.join(lines)+'\n'
if not index.is_file() or index.read_text()!=updated:
    pending[index]=updated
for file in (root / 'appendix-f').rglob('*.lean'):
    for key in re.findall(r'`(eq:[^`]+)`', file.read_text()):
        if key not in equations:
            raise SystemExit(f"Missing Lean documentation label {key} in {file}")
if pending and not args.write:
    raise SystemExit("Stale equation references in " + ", ".join(str(f.relative_to(root)) for f in pending))
for f,t in pending.items():
    f.write_text(t)
print(f"Verified {sum(counts.values())} references to {len(seen)} equations. Updated {len(pending)} files.")
