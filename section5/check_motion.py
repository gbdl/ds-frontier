"""Variation of the classical Hessian over the allowed displacements.

Use a series with nonnegative coefficients to dominate Taylor coefficients
of the two-derivative energy at radius 16. The majorizing expressions below
are analytic inputs, NOT the potential. Differentiating them gives bounds
on changes in half the Hessian. See Methods.md for units and scope.
"""

import numpy as np
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_stiffness import bianchi_rows


def envelope(v, bulk, wall):
    # Background widths bulk and wall enclose the whole displacement range.
    # v is a test variation with six independent slots. Differentiate in v.
    # For the background use worst-case values for all fields simultaneously.
    Srow, Jrow = bianchi_rows()
    x = bulk + sum(v[:4])  # l1 >= l2, only needed for a normalization remainder
    p, r = bulk + v[4], wall + v[5]
    U = np.sqrt(2) * (bulk + v[0])
    R, T, Z = (2 * (bulk + d) for d in v[1:4])
    S = 2.070 * bulk + Srow @ v[:4]
    j = 2.033 * bulk + Jrow @ v[:4]

    # Fourier bounds convert rms gradients to peak field variations.
    peak = 2.17e6 * 6.325e-9
    gap = 6.325e-9 / 3.18e-6
    B, zeta, h, N = peak * U, peak * S, peak * p, peak * j
    L, invL, invK = 1 + h, 1 / (1 - h), 1 / (0.987 - N)
    metric = np.exp(2 * B)
    H = np.cosh(np.sqrt(2) * B)
    E = 1.47 * B
    # Bulk flux induced by varying the wall Chern-Simons form.
    first = 0.00354 * r
    higher = 0.174 * r * r + 0.072 * r**3
    lift = first + higher
    # Upper sums for the transverse square and the nonlinear part of P.
    transverse = (
        T
        + lift
        + zeta * (S + lift)
        + (zeta**2 + zeta**3) * (Z + lift)
        + (metric - 1 - 2 * B) * 0.039 / peak
        + (metric - 1) * j
    )
    factor = np.exp(E) * invL**1.5
    nonlinear = (
        factor * (higher + (np.sqrt(2) * zeta + np.sqrt(1.5) * zeta**2) * (Z + lift))
        + (factor - 1) * (np.sqrt(2) * S + first)
        + ((np.exp(E) - 1) * L - E) * 2 * 0.1045 / peak
    )
    gradients = (
        2 * U**2 * L**2 * metric * H**2
        + 2 * np.sqrt(5) * p * U * L * (metric - 1)
        + 8 * p * p * metric / 3
        + metric * H**2 * (L * U + 0.578 * p) ** 2 / 2
    )
    source_square = np.exp(1.8 * B) * (2 * p + invK * L * transverse) ** 2 / 4
    wrapped_square = (
        invK * (0.000069 + R + first + 1.79 * gap * p + nonlinear) ** 2 / 4
        + 1.763 * nonlinear / 2
    )
    two_legs = (
        np.exp(3.20 * B)
        * invL**2
        * (1 + np.sqrt(3) * zeta) ** 2
        * (Z + lift) ** 2
        * (1.005 + N)
        / 4
    )
    magnetic = (
        2
        * invK
        * invL**2
        * np.exp(3.20 * B)
        * (0.65 + np.exp(1.42 * zeta) * (1.110 * r + 0.242 * r * r)) ** 2
    )
    energy = gradients + source_square + wrapped_square + two_legs + magnetic
    change = (
        0.00376 * gap * (U + p)
        + (1.005 + N) * L * np.exp(B)
        - 1.005
        - N
        - 1.005 * (h + B)
    )
    return energy + (1 + 2 * x + 2 * p + energy) * ((1 - change) ** -2 - 1)


def quadratic(bulk, wall, radius):
    # Cauchy's coefficient formula. Averaging f(t) exp(-2i theta) around
    # t=radius exp(i theta) extracts its t^2 coefficient. Evaluate at two
    # radii to check convergence. Polarization recovers mixed entries.
    phase = np.exp(2j * np.pi * np.arange(32) / 32)

    def coefficient(direction):
        v = np.outer(direction, radius * phase)
        return np.mean(envelope(v, bulk, wall) / phase**2).real / radius**2

    eye = np.eye(6)
    return np.array(
        [[(coefficient(i + j) - coefficient(i - j)) / 4 for j in eye] for i in eye]
    )


def losses(bulk, wall, radius):
    d = quadratic(bulk, wall, radius) - quadratic(0, 0, radius)
    assert np.min(d) > -1.0e-9
    # Euclidean operator norm over the four independent physical slots.
    blocks = [slice(0, 4), slice(4, 5), slice(5, 6)]
    return np.array([[np.linalg.norm(d[i, j], 2) for j in blocks] for i in blocks])


def wall_identities():
    # Fourier labels under the half-translation. Multiply first, then lift.
    # Tangential differentiation multiplies by the summed label (omit 2 pi i).
    for labels in ((2,), (1,), (1, 1), (1, 2), (1, 1, 1)):
        n = sum(labels)
        sign = (-1)**n
        for t in (1, n):
            def lift(z):
                return ((1-2*z) - 2*z*sign) * t
            assert lift(0) == t and lift(.5) == -sign*t
            assert sign*lift(.5-.125) == -lift(.125)
            assert 2*(lift(.5)-lift(0)) == (-4 if sign == 1 else 0)*t

    # Implicitly differentiate k Z/2 + 2 h k^3 at h=0, in units k^4/Z.
    dk2 = -2*2/.5
    heat_ratio = 4*(9/2)  # Gamma(11/2)/Gamma(9/2), stripping d^-2
    assert dk2 == -8 and heat_ratio == 18
    # Differentiate d^s f(x), x=d_z/d, four times in d_z.
    x = np.polynomial.Polynomial([0, 1])
    f = x**0
    for s in range(-9, -13, -1):
        f = s*x*f + (1-x*x)*f.deriv()
    assert f == 9*(33-858*x**2+2145*x**4)
    assert -dk2*9/heat_ratio == 4


def run():
    wall_identities()
    cap = np.array(
        [
            [0.0285, 0.0168, 0.00275],
            [0.0168, 0.0041, 0.00113],
            [0.00275, 0.00113, 0.0441],
        ]
    )
    for b, a in [(0.01370, 0.00245), (0.021, 0.00305)]:
        v = losses(b, a, 0.1)
        np.testing.assert_allclose(v, losses(b, a, 0.05), atol=1e-9, rtol=1e-7)
        print("Widths", b, a, "physical bulk, warp, wall")
        print(v)
        assert np.all(v < cap)
    # At the matched point constant bulk coefficients do not couple
    # distinct Fourier bands. The residual overlaps below are analytic
    # estimates (rows long, columns short). Combine bulk and warp by
    # operator norm; a mixed block need not be symmetric.
    overlaps = np.array(
        [[0.070, 0.038, 0.001], [0.025, 0.0005, 0.001], [0.011, 0.0045, 0.014]]
    )
    for fraction, limits in [
        (1.0, [0.120, 0.0044, 0.0153, 0.059]),
        (0.37, [0.100, 0.0035, 0.014, 0.037]),
    ]:
        c = overlaps + fraction * cap
        result = np.array(
            [
                np.linalg.norm(c[:2, :2], 2),
                np.linalg.norm(c[:2, 2]),
                np.linalg.norm(c[2, :2]),
                c[2, 2],
            ]
        )
        print("Long-short coupling norms, fraction", fraction, ":", result)
        assert np.all(result < limits)
    # Initial short gauge drive only. Average the positive change along
    # the long ray, where each term of degree k>0 gains 1/(k+1) <= 1/2.
    col = losses(.00670, .00160, .1)[:, 2]
    np.testing.assert_allclose(col, losses(.00670, .00160, .05)[:, 2],
                               atol=1e-9, rtol=1e-7)
    b, p, a = overlaps[:, 2] + col/2
    assert np.hypot(b, p) < .0020 and a < .0212
    print("Averaged classical couplings to the short gauge drive", np.hypot(b, p), a)


if __name__ == "__main__":
    run()
