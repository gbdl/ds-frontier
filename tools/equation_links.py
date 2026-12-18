import re

# Known links per document. Keep counts in sync with the equation references.
counts = {
    'Lean-equations.md': 18,
    'Stability12/README.md': 1,
    'section5/README.md': 8,
    'section5/Methods.md': 39,
    'section5/Additional-modes.md': 18,
    'section5/Short-packets.md': 4,
    'section5/cutoff/xy_fibre/Sectors.md': 1,
    'section5/independent/xy_fibre/Sectors.md': 1,
    'section5/Start-here.html': 71,
}
md = re.compile(r'\[\((?P<num>[^)]+)\)\]\((?P<url>(?:\.\./)*\.paper-cache/main\.pdf)#page=(?P<pg>\d+) "(?P<key>[^"]+)"\)')
html = re.compile(r'<a href="(?P<url>(?:\.\./)*\.paper-cache/main\.pdf)#page=(?P<pg>\d+)" target="_blank" rel="noopener" title="(?P<key>[^"]+)">\((?P<num>[^)]+)\)</a>')
