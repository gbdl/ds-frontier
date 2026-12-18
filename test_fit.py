"""Run python test_fit.py from the repository root. Tests both standalone copies."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parent
paths = [ROOT / folder / "check_minimum.py" for folder in ("section5", "VolumeBarrier")]


def load(path):
    spec = spec_from_file_location(path.parent.name, path)
    m = module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def runaway(x, *args):
    return np.exp(-x[0]), -np.exp(-x)


def saddle(x, *args):
    return (x[0]**2 - x[1]**2) / 2, x * [1, -1]


class FitTests(unittest.TestCase):
    def test_identical_copies(self):
        self.assertEqual(paths[0].read_bytes(), paths[1].read_bytes())

    def test_reference_minimum(self):
        for path in paths:
            with self.subTest(package=path.parent.name):
                m = load(path)
                j = m.images(3800.)
                x = m.fit(j)
                val, grad = m.value_gradient(x, j)
                mat = m.hessian(x, j)
                self.assertAlmostEqual(val, 0.0010068417, delta=2e-9)
                self.assertGreater(np.linalg.eigvalsh(mat)[0], 0.016)
                self.assertLess(np.max(abs(grad)), 1e-8)
                self.assertLess(np.max(abs(np.linalg.solve(mat, grad))), 1e-8)

    def test_runaway_and_saddle(self):
        for path in paths:
            m = load(path)
            for fn, dim in ((runaway, 1), (saddle, 2)):
                with self.subTest(package=path.parent.name, problem=fn.__name__):
                    with patch.object(m, "value_gradient", fn):
                        with self.assertRaises(RuntimeError):
                            m.fit(None, np.zeros(dim))

    def test_independent_guards(self):
        # Isolate each guard, even if the solver otherwise claims success.
        t = np.exp(-40.)
        for path in paths:
            m = load(path)
            for success, x, v, g, h, reason in [
                (False, 0., 0., 0., 1., "solver failed"),
                (True, np.nan, 0., 0., 1., "Nonfinite field"),
                (True, 0., np.inf, 0., 1., "Nonfinite energy"),
                (True, 0., 0., np.nan, 1., "Nonfinite energy"),
                (True, 0., 0., 1e-5, 1., "Gradient too large"),
                (True, 0., 0., 0., np.nan, "Nonfinite Hessian"),
                (True, 0., 0., 0., 0., "positive definite"),
                (True, 40., t, -t, t, "Newton step too large"),
            ]:
                with self.subTest(package=path.parent.name, reason=reason, value=v):
                    ans = SimpleNamespace(success=success, x=np.array([x]), message="test")
                    with (
                        patch.object(m, "root", return_value=ans),
                        patch.object(m, "value_gradient", return_value=(v, np.array([g]))),
                        patch.object(m, "hessian", return_value=np.array([[h]])),
                        self.assertRaisesRegex(RuntimeError, reason),
                    ):
                        m.fit(None, np.zeros(1))


if __name__ == "__main__":
    unittest.main()
