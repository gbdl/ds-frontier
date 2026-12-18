"""Exercise both sides of the manuscript comparisons with small offline cases."""
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import unittest

from paper_reports import check_rows, compare_flux, compare_barrier_tables
from section5.paper_values import Paper, number


class DisplayTests(unittest.TestCase):
    expression = r"E/M^4\geq\tfrac{@}{@}."
    tex = (r"\begin{equation}\label{eq:test}E/M^4\geq"
           r"\tfrac{1.2\times10^{-3}}{2}.\end{equation}")

    def compare(self, tex):
        Paper(tex).eq("test", self.expression, .0012, 2)

    def test_layout(self):
        self.compare(self.tex)
        self.compare(self.tex.replace("1.2", " % -1.2\n\\, 1.20 "))
        self.compare("% "+self.tex+"\n"+self.tex)

    def test_changed_claim(self):
        for before, after in [
            ("1.2", "- 1.2"), ("1.2", "11.2"), ("-3", "-30"),
            ("M^4", "M^2"), ("{2}", "{20}"), ("geq", "leq"),
            ("geq", "ge q"), (".\\end", "-1.\\end"),
        ]:
            with self.subTest(change=after), self.assertRaises(AssertionError):
                self.compare(self.tex.replace(before, after))

    def test_missing_and_duplicate(self):
        for tex in ("% "+self.tex, self.tex*2):
            with self.assertRaises(AssertionError):
                self.compare(tex)

    def test_complete_cell(self):
        self.assertEqual(number(r"$- \,1.2\times10^3$"), -1200)
        for cell in ("$", "NaN", "1+2", "0.1x", r"$1\times10^-12$"):
            with self.subTest(cell=cell), self.assertRaises(AssertionError):
                number(cell)


class TableTests(unittest.TestCase):
    header = r"Operator & $S$ at $1/\lp$"

    def compare(self, rows, header=None):
        tex = (r"\begin{tabular}{lr}\toprule " + (header or self.header)
               + r"\\\midrule " + rows + r"\bottomrule\end{tabular}")
        result = {}
        for key, value in Paper(tex).rows(self.header):
            self.assertNotIn(key, result)
            result[key] = number(value)
        check_rows("operators", result, {"A": -1, "B": 2})

    def test_row_identity(self):
        self.compare(r"B&$2$\\ A&$-1$\\")
        for rows in (r"A&$2$\\ B&$-1$\\", r"A&$-1$\\", r"A&$-1$\\ A&$2$\\"):
            with self.subTest(rows=rows), self.assertRaises(AssertionError):
                self.compare(rows)

    def test_units(self):
        with self.assertRaises(AssertionError):
            self.compare(r"A&-1\\B&2\\", self.header.replace("1/", "2/"))


class NeighborTests(unittest.TestCase):
    tex = r"""
        $g=79968$, one step to $g=79976$ raises $V_{\mathrm{ref,min}}/M_4^4$
        by $1\times10^{-36}$. The consecutive values $g=79856$ and $g=79864$
        give $V_{\mathrm{ref,min}}/M_4^4=-2\times10^{-36}$ and $+3\times10^{-36}$,
        respectively. The local spacing at this crossing is therefore
        $5\times10^{-36}$ in Planck units."""
    split = ["step 79968 5", "step 79976 6", "step 79856 -2", "step 79864 3"]

    def test_source_and_both_calculations(self):
        compare_flux(Paper(self.tex), self.split*2)
        with self.assertRaises(AssertionError):
            compare_flux(Paper(self.tex.replace("-2", "+2")), self.split*2)
        with self.assertRaises(AssertionError):
            compare_flux(Paper(self.tex), self.split+self.split[:-1]+["step 79864 4"])


class PairedBarrierTests(unittest.TestCase):
    """Use distributed transcripts as fixtures. The runner uses fresh reports."""

    @classmethod
    def setUpClass(cls):
        root = Path(__file__).resolve().parents[1]
        manuscript = root.parent / "arxiv/main.tex"
        if not manuscript.is_file():
            raise unittest.SkipTest("Paired manuscript unavailable")
        cls.tex = manuscript.read_text(encoding="utf-8")
        cls.reports = {
            cmd: (root / "VolumeBarrier" / filename).read_text(encoding="utf-8").splitlines()
            for cmd, filename in [
                ("check_barrier.py", "expected.txt"),
                ("check_mergers.py", "merger-output.txt"),
                ("check_finite_bulk.py", "finite-bulk-output.txt"),
            ]
        }

    def test_manuscript_and_relabelled_calculation(self):
        with redirect_stdout(StringIO()):
            compare_barrier_tables(self.tex, self.reports)
        swaps = {"B G8": "B (Riem2)^2", "B (Riem2)^2": "B G8"}
        changed = self.reports["check_barrier.py"].copy()
        for i, row in enumerate(changed):
            for key, value in swaps.items():
                if row.startswith(key+" "):
                    changed[i] = value + row[len(key):]
        with self.assertRaisesRegex(AssertionError, "slopes"):
            compare_barrier_tables(self.tex, {**self.reports, "check_barrier.py": changed})

    def test_inconsistent_slope_sign(self):
        changed = self.reports["check_barrier.py"].copy()
        i, = [i for i, row in enumerate(changed) if row.startswith("B G8 ")]
        prefix, slope = changed[i].rsplit(None, 1)
        changed[i] = f"{prefix} {-float(slope)}"
        with self.assertRaisesRegex(AssertionError, "B G8"):
            compare_barrier_tables(self.tex, {**self.reports, "check_barrier.py": changed})
