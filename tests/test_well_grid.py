"""An incomplete grid or an easier tolerance must not pass the well test."""
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "section5"))
from check_finite_well import CellBound, checked_grid


class WellGridTest(unittest.TestCase):
    centers = (-0.13, 0.18)
    first, last = (CellBound(c, 405e-6, 2, (1, 1, 1, 1)) for c in centers)

    def test_summary_reports_tested_allowance(self):
        with redirect_stdout(StringIO()) as result:
            checked_grid("Existence", [self.first, self.last], self.centers, 405e-6, 2)
        self.assertIn("0.000405 2 -0.13 0.18", result.getvalue())

    def test_every_center_must_use_the_required_allowance_and_level(self):
        for cells in ([], [self.first], [self.first, self.first],
                      [self.first, self.last._replace(allowance=300e-6)],
                      [self.first, self.last._replace(level=1)]):
            with self.subTest(cells=cells), self.assertRaises(ValueError):
                checked_grid("Existence", cells, self.centers, 405e-6, 2)
