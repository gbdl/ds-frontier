"""Exercise solver convergence and independent minimum checks on small examples."""

from contextlib import redirect_stdout
from io import StringIO
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from section5 import check_flux_steps as flux


def result(status):
    return SimpleNamespace(success=status == 1, status=status, x=np.array([0.1]), message="test")


class FluxStepTests(unittest.TestCase):
    def setUp(self):
        self.output = self.enterContext(redirect_stdout(StringIO()))

    def test_retry_from_stalled_point(self):
        stalled = result(5)
        solve = flux.root

        def retry(fun, start, **kwargs):
            if "method" not in kwargs:
                return stalled
            self.assertEqual(kwargs["method"], "lm")
            np.testing.assert_array_equal(start, stalled.x)
            return solve(fun, start, **kwargs)

        with (
            patch.object(flux, "root", side_effect=retry) as solver,
            patch.object(flux, "energy", side_effect=lambda z, *_: (z @ z / 2, z)),
            patch.object(flux, "hessian", return_value=np.eye(1)),
        ):
            x, *_ = flux.fit(np.ones(1), None, 1e-5, 79968)
            self.assertEqual(solver.call_count, 2)
            self.assertIn("retrying", self.output.getvalue())
            self.assertLess(abs(x[0]), 1e-8)

    def test_solver_failure(self):
        for statuses in [(4,), (5, 5)]:
            with (
                self.subTest(statuses=statuses),
                patch.object(flux, "root", side_effect=[result(s) for s in statuses]),
                self.assertRaisesRegex(RuntimeError, "solver failed"),
            ):
                flux.fit(np.ones(1), None, 1e-5, 79968)

    def test_reject_invalid_retry_results(self):
        for grad, hess, reason in [
            (np.nan, 1, "nonfinite"),
            (0, -1, "minimum check"),
            (1e-6, 1, "minimum check"),
            (1e-9, 0.01, "Newton step"),
        ]:
            with (
                self.subTest(grad=grad, hess=hess),
                patch.object(flux, "root", side_effect=[result(5), result(1)]),
                patch.object(flux, "energy", return_value=(0.0, np.array([grad]))),
                patch.object(flux, "hessian", return_value=np.array([[hess]])),
                self.assertRaisesRegex(RuntimeError, reason),
            ):
                flux.fit(np.ones(1), None, 1e-5, 79968)
