"""Build the offline §5 reader from local notes and recorded files.

Tested with markdown-it-py 4.2.0, mdit-py-plugins 0.6.1, latex2mathml 3.81.0
and beautifulsoup4 4.14.3.
No network access or scientific scripts are used during the build.
"""

from html import escape
from pathlib import Path
import re
import posixpath

from bs4 import BeautifulSoup
from latex2mathml.converter import convert
from markdown_it import MarkdownIt
from mdit_py_plugins.dollarmath import dollarmath_plugin
from reader_files import reader_paths

root = Path(__file__).resolve().parents[1] / "section5"
paths = reader_paths(root.parent)


def identifier(path):
    if "/" in path:
        return path.replace("independent/", "ind/").replace("/", "-").replace(".", "-")
    return {
        "README.md": "checking-the-twist-four-minimum",
        "Methods.md": "how-to-check-the-energy-comparison",
        "example-output.txt": "transcript",
    }.get(path, Path(path).stem.lower() if path.endswith(".md") else Path(path).stem)


ids = {p: identifier(p) for p in paths}


def raw(p):
    return (root / p).read_bytes().decode("utf-8")


def link(key, label):
    return f'<a href="#{escape(key)}">{escape(label)}</a>'


def math(tex, opts):
    return convert(tex, display="block" if opts["display_mode"] else "inline")


md = (
    MarkdownIt()
    .enable("table")
    .use(dollarmath_plugin, renderer=math, double_inline=True)
)
notes, targets, guide = {}, {}, []
for p in paths:
    if not p.endswith(".md"):
        continue
    body = BeautifulSoup(md.render(raw(p)), "html.parser")
    # Inline $$...$$ produces a div in a paragraph. Keep the display
    # layout while avoiding browser-dependent HTML paragraph repairs.
    for t in body.select("div.math.inline"):
        t.name = "span"
        t["class"] = ["math", "block"]
    key = ids[p]
    # Part 8 occurs twice in the Markdown. Keep both versions and namespace
    # the extract's local IDs so the primary guide remains the canonical target.
    if p == "Additional-modes.md":
        for t in body.select("[id]"):
            old = t["id"]
            targets[p, old] = t["id"] = key + "-" + old
    count = 0
    for h in body.select("h1,h2,h3,h4,h5,h6"):
        label = h.get_text(strip=False)
        slug = re.sub(r"\s+", "-", re.sub(r"[^\w -]", "", label.lower()).strip())
        name = key + "-" + slug
        if h.name == "h2":
            count += 1
            if p in ("README.md", "Methods.md"):
                name = slug
            elif p == "Inputs.md" and count <= 5:
                name = (
                    "inputs-index",
                    "eft-table",
                    "inputs-constraint",
                    "inputs-judgment",
                    "inputs-norms",
                )[count - 1]
            elif "/" not in p:
                name = f"inputs-{key}-{count}"
        if p == "Methods.md":
            if h.name == "h2":
                guide.append(link(name, label))
            if h.name == "h3":
                name = {
                    "charged-wall-field": "charged-wall-field",
                    "kinetic-energy": "kinetic-energy",
                    "putting-the-energy-comparison-together": "energy-comparison",
                    "vacuum-energy-and-hubble-scale-at-the-corrected-minimum": "vacuum-range",
                }.get(slug, name)
                if match := re.match(r"8\.([1-4])\b", label):
                    name = "modes-" + match[1]
        if (p, slug) in targets:
            name += f"-{len(targets)}"
        h["id"] = name
        targets.setdefault((p, slug), name)
    if p == "Methods.md":
        for t in body.select("p"):
            if t.get_text().startswith("How to read part 8"):
                t["id"] = "modes-5"
                break
    notes[p] = body


def relative(p, path):
    return posixpath.normpath(posixpath.join(posixpath.dirname(p), path)) if path else p


def render(p):
    b = notes[p]
    for t in b.select("a[href]"):
        href = t["href"]
        if re.match(r"\w+:", href):
            continue
        path, sep, frag = href.partition("#")
        dest = relative(p, path)
        if dest in ids:
            t["href"] = "#" + targets.get((dest, frag), frag or ids[dest])
        else:
            t["href"] = dest + sep + frag
    for t in b.select("code"):
        if t.find_parent(["a", "pre"]):
            continue
        name = t.get_text()
        dest = relative(p, name)
        if dest in ids:
            t.wrap(b.new_tag("a", href="#" + ids[dest]))
    html = str(b)
    # Keep the literal attribute order required by sync_equations.py.
    return re.sub(
        r'(<a href="[^"]*main\.pdf#page=\d+") title=',
        r'\1 target="_blank" rel="noopener" title=',
        html,
    )


def log(source):
    rows = []
    marks = {
        "[Calculated here] Note D. odd_wall": "forces",
        "[Model input or derived bound] Note A and note B": "stiffness",
        "[Model input or derived bound] Part 7, check_relaxation": "mix",
        "[Model input or derived bound] Part 8.3": "motion",
        "[Model input or derived bound] Notes A and B": "stiffness",
        "[Estimated by EFT] Note C allows joint changes": "mix",
        "[Estimated by EFT] The residual force acts": "motion",
        "[Estimated by EFT] Kinetic energy.": "kinetic",
        "Table 3 total": "total",
    }
    for row in source.splitlines(keepends=True):
        name = row.strip()
        field = next((v for k, v in marks.items() if name.startswith(k)), None)
        if name in ids and name.endswith(".py"):
            field = ids[name]
        value = re.sub(
            r"[a-zA-Z_][\w-]*\.(?:py|md)\b",
            lambda m: link(ids[m[0]], m[0]) if m[0] in ids else m[0],
            escape(row),
        )
        rows.append(f'<span id="run-{field}">{value}</span>' if field else value)
    return '<pre id="log">' + "".join(rows) + "</pre>"


def file(p):
    label = p
    if p in notes:
        h = notes[p].find("h1")
        if h:
            label += " · " + h.get_text()
        content = render(p)
    elif p == "example-output.txt":
        content = log(raw(p))
    else:
        content = "<pre>" + escape(raw(p)) + "</pre>"
    return f'<details id="{ids[p]}" data-file="{p}"><summary>{escape(label)}</summary>{content}</details>'


out = [
    """<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Twist-four · Appendix C reader</title>
<style>
*{box-sizing:border-box;scroll-margin-top:20px}
body{margin:auto;max-width:1240px;padding:30px;display:grid;grid-template-columns:270px minmax(0,1fr);gap:38px;color:#203344;background:#fff;font:16.5px/1.63 system-ui,sans-serif}
nav{position:sticky;top:22px;height:fit-content;max-height:91vh;overflow:auto;font-size:14px;background:#eff5f6;padding:20px;border-radius:12px}
nav a{display:block;margin:9px 0;text-decoration:none}a{color:#09637b;text-underline-offset:3px}a:hover{text-decoration:underline;color:#07384f}
header{background:#fff6e9;border-left:5px solid #b46524;padding:22px 26px;border-radius:6px}
header strong,nav strong{letter-spacing:.06em;text-transform:uppercase;font-size:13px}
header h1{margin:.32em 0}header p{margin:.6em 0}
h1,h2,h3{line-height:1.3;color:#122d42}h1{font-size:1.75em}h2{font-size:1.3em;padding-top:.7em;border-top:1px solid #bbd0dc;margin-top:2em}
main{overflow-wrap:anywhere}details{border:1px solid #c9d8e1;border-radius:7px;padding:11px 15px;margin:.55em 0}summary{cursor:pointer;color:#125673;font-weight:600}
table,pre,.math.block{max-width:100%;display:block;overflow:auto}table{border-collapse:collapse;font-size:.92em}th,td{padding:8px;border-bottom:1px solid #cbdbe2;vertical-align:top;text-align:left}th,pre{background:#f3f6f9}
pre{padding:14px;font-size:13.5px;line-height:1.55}#log{white-space:pre-wrap}code{font-size:.92em}pre code{font-size:inherit}
.math.inline{display:inline-block;max-width:100%;overflow:auto;vertical-align:middle}
@media(max-width:800px){body{display:flex;flex-direction:column;padding:14px;gap:14px}nav{position:static;max-height:22vh}header{padding:16px}}
</style></head><body><nav><strong>Twist-four · §5</strong>
<a href="#top">Reading guide</a><a href="#inputs-guide">Notes and assumptions</a>
<details><summary>Eight-part guide</summary>""",
    *guide,
    """</details>
<a href="#short-packets">Short-wave cost</a><a href="#modes-3">Joint stiffness</a><a href="#modes-4">Motion and energy</a>
<a href="#independent">Complementary calculations</a><a href="#cutoff">Cutoff comparison</a>
<a href="#recorded-output">Recorded runs</a><a href="#files">Python and data</a></nav>
<main id="top"><header><strong>Twist-four compactification</strong>
<h1>Checking the short-wave response</h1>
<p>See §5.5 and Appendix C in the <a href="../.paper-cache/main.pdf" target="_blank" rel="noopener">paired manuscript PDF</a>. In the combined paper and supplements ZIP, PDF links work offline as soon as you extract the full archive. For the standalone repository, run <code>python fetch_paper.py</code> from its root to enable local PDF links. For a local copy, add <code>--paper path/to/main.tex</code> with the PDF beside the source.</p>
<p>The modeled interactions leave at least <b>48.7%</b> of the original short-wave cost. We assume <b>28%</b> for the full sector. With the other stated inputs the joint motion stays below <b>12.44</b> in a tested radius of <b>14</b>.</p>""",
]
quick = [
    ("modes-3", "Joint stiffness"),
    ("modes-4", "Motion and energy"),
    ("assumptions", "EFT assumptions"),
    ("sensitivity", "Sensitivity tests"),
    ("transcript", "Numerical run"),
]
if "Short-packets.md" in ids:
    quick.insert(1, ("short-packets", "Short-wave packets"))
out += [
    " · ".join(link(*x) for x in quick),
    "</header>",
    file("README.md"),
    '<h2 id="inputs-guide">Notes and assumptions</h2>',
]
out += [file(p) for p in notes if "/" not in p and p not in ("README.md", "Methods.md")]
out += [
    f'<article id="{ids["Methods.md"]}" data-file="Methods.md">',
    render("Methods.md"),
    "</article>",
]
for key, label, prefix in [
    ("independent", "Complementary calculations", "ind"),
    ("cutoff", "Cutoff comparison", "cutoff"),
]:
    group = [p for p in paths if p.startswith(key + "/")]
    out += [f'<h2 id="{key}">{label}</h2>'] + [file(p) for p in group if p in notes]
    out += [f'<details id="{prefix}-files"><summary>Scripts and saved data</summary>']
    out += [file(p) for p in group if p not in notes] + ["</details>"]
others = [
    p for p in paths if p not in notes and not p.startswith(("independent/", "cutoff/"))
]
out += ['<h2 id="recorded-output">Recorded runs</h2>'] + [
    file(p) for p in others if p.endswith("-output.txt")
]
out += ['<h2 id="files">Python and data</h2>'] + [
    file(p) for p in others if not p.endswith("-output.txt")
]
out += ["""</main><script>
function jump(){const el=document.getElementById(decodeURIComponent(location.hash.slice(1)));
if(!el)return; for(let p=el;p;p=p.parentElement)if(p.tagName==="DETAILS")p.open=true;
el.scrollIntoView();}
addEventListener("hashchange",jump);addEventListener("load",jump);
document.addEventListener("click",e=>{const a=e.target.closest("a");
if(a && a.hash && a.getAttribute("href")===location.hash)jump();});
</script></body></html>"""]
result = "\n".join(out) + "\n"
tree = BeautifulSoup(result, "html.parser")
keys = [e["id"] for e in tree.select("[id]")]
assert len(keys) == len(set(keys)), [k for k in keys if keys.count(k) > 1]
missing = set(e["href"][1:] for e in tree.select('a[href^="#"]')) - set(keys)
assert not missing, missing
embedded = tree.select("[data-file]")
assert sorted(t["data-file"] for t in embedded) == paths
for t in embedded:
    p = t["data-file"]
    if p not in notes:
        assert t.pre.get_text() == raw(p), p
(root / "Start-here.html").write_bytes(result.encode())
print(
    f"{len(notes)} Markdown notes, {sum(p.endswith('.py') for p in paths)} Python files, "
    f"{len(paths)} files total, {result.count('.paper-cache/main.pdf#page=')} equation links."
)
