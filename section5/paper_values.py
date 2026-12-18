"""Read numerical displays from the accompanying LaTeX manuscript.

Templates use @ for a signed number, including any power of ten. Equations
and cells must match in full. For inline results use a unique passage that
includes the quantity and its units. An unrecognized expression is an error.
"""
import math
import re


def compact(tex):
    # Match each escape as a unit so \% and \\% differ. Mark the
    # end of each control word before removing comments or spaces.
    def token(m):
        if m.lastgroup == "layout":
            return ""
        return m[0] + ("\0" if m.lastgroup == "word" else "")

    tex = re.sub(
        r"(?P<layout>%[^\n]*|~|\\hspace\{[^{}]*\}|"
        r"\\(?:qquad|quad|notag)(?![a-zA-Z])|\\[,;:! ])|"
        r"(?P<word>\\[a-zA-Z]+)|\\.", token, tex, flags=re.S)
    tex = re.sub("\0(?=[a-zA-Z])", " ", "".join(tex.split()))
    return tex.replace("\0", "")


NUMBER = r"[+-]?(?:\d+(?:\.\d+)?|\.\d+)(?:\\times10\^(?:\{[+-]?\d+\}|\d))?"


def number(cell):
    cell = compact(cell)
    if cell.startswith("$") and cell.endswith("$"):
        cell = cell[1:-1]
    assert re.fullmatch(NUMBER, cell), f"Invalid numerical cell {cell!r}"
    value = float(cell.replace(r"\times10^", "e").replace("{", "").replace("}", ""))
    assert math.isfinite(value), cell
    return value


class Paper:
    def __init__(self, tex):
        self.source = compact(tex)

    def block(self, label, env):
        mark = r"\label{" + label + "}"
        bodies = re.findall(r"\\begin\{"+env+r"\}(.*?)\\end\{"+env+r"\}", self.source)
        hits = [b for b in bodies if mark in b]
        assert self.source.count(mark) == len(hits) == 1, f"Expected one {env} with {label}"
        return hits[0].replace(mark, "")

    def read(self, template, *expected, label=None, env="equation", passage=False):
        source = self.block(label, env) if label else self.source
        pattern = ("("+NUMBER+")").join(map(re.escape, compact(template).split("@")))
        if label and not passage:
            match = re.fullmatch(pattern, source)
            assert match, f"{label}: expected structure {template}\nFound {source}"
        else:
            hits = list(re.finditer(pattern, source))
            assert len(hits) == 1, f"Expected one passage matching {template}, found {len(hits)}"
            match = hits[0]
        printed = tuple(map(number, match.groups()))
        if expected:
            assert printed == expected, f"{label or template}: printed {printed}, expected {expected}"
        return printed

    def eq(self, key, template, *expected, env="equation"):
        return self.read(template, *expected, label="eq:"+key, env=env)

    def rows(self, header, label=None):
        source = self.block(label, "table") if label else self.source
        start = compact(r"\toprule " + header + r"\\\midrule")
        tables = re.findall(r"\\begin\{tabular\}(.*?)\\end\{tabular\}", source)
        hits = [t for t in tables if start in t]
        assert len(hits) == 1, f"Expected one table headed {header}"
        _, body = hits[0].split(start)
        body, _ = body.split(r"\bottomrule")
        *rows, end = body.replace(r"\midrule", "").split(r"\\")
        assert rows and not end, f"Incomplete table {header}"
        return [r.strip().split("&") for r in rows]


def sig(value, digits=3):
    return float(format(value, f".{digits}g"))
