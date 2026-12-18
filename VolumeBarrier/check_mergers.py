"""Reproduce the last column of the merger table in section 5.6.

Work at fixed flux. Keep only E+cU for each of the two specified U's.
The compact angles are spectators. Both corrections are independent of b.
"""

import os
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
for k in (
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "OMP_NUM_THREADS",
):
    os.environ[k] = "1"
sys.path.insert(0, str(Path(__file__).resolve().parent / "survey"))
import numpy as np
from scipy.linalg import null_space
from scipy.optimize import root
from survey import U, ref, get, hess, vol, spectral, geom
from model import T
from check_minimum import Q

N = null_space(vol[None, :])  # tangents at fixed log volume
d = vol / (vol @ vol)  # one unit of log volume


def wall_curvature(x):
    (X, Y, L, V, F, W, Z), (dx, dy, dw), scale = geom(x)
    r = Q * 79966 / (X * Y * F * Z) - 8 * Q * dx * dy / (L * V * F * Z)
    return scale * (64 * Q / (Z * (X * Y) ** 2) + 16 * Q * r / (X * Y * F * Z))


def run(which, cut):
    m, s, H, V, B, _, k = ref(cut)
    if which == "smooth bulk":
        scale, p, typ = 0.75, 6, 2.0e31

        def insertion(y):
            return U("B (Riem2)^2", y, cut)

    else:
        scale, p, typ = 0.50, 7, 4.0e4

        def insertion(y):
            u, g = spectral(y, cut, 7)
            return -2 * u, -2 * g  # action convention

    def pot(y, t):
        v, g = get(y, {}, 1.0, cut)
        u, j = insertion(y)
        c = t * typ / scale**p
        return v + c * u, g + c * j

    def jac(y, t):
        return hess(lambda x: pot(x, t), y)

    def equations(z):
        y, t = z[:-1], z[-1]
        h = jac(y, t)
        cross = np.dot(N.T, np.dot(h, d))
        relaxed = d @ h @ d - cross @ np.linalg.solve(np.dot(N.T, np.dot(h, N)), cross)
        return np.r_[pot(y, t)[1], 0.05 * relaxed / k]

    sol = root(
        equations, np.r_[0.6 * m + 0.4 * s, 1.0], tol=1.0e-10, options={"eps": 1.0e-9}
    )
    assert max(abs(equations(sol.x))) < 2.0e-8
    y, t = sol.x[:-1], sol.x[-1]
    h = jac(y, t)
    ev, W = np.linalg.eigh(h)
    assert (
        abs(ev[0]) < 1.0e-6
        and ev[1] > 0
        and np.linalg.eigvalsh(np.dot(N.T, np.dot(h, N)))[0] > 0
    )
    assert wall_curvature(y) > 0 and pot(y, t)[0] > 0
    # In the null direction, the gradient changes with t. The third
    # derivative has the same sign, so the two roots exist on the low-t side.
    u = W[:, 0] * np.sign(vol @ W[:, 0])
    slope = typ / scale**p * (u @ insertion(y)[1])
    step = 1.0e-4
    third = u @ (jac(y + step * u, t) - jac(y - step * u, t)) @ u / (2 * step)
    assert slope * third > 1.0e-8
    c = t * typ
    print(
        which,
        "cut",
        cut,
        "c = %.9g" % c,
        "equivalent M ell_11 = %.7g" % (scale / c ** (1 / p)),
    )
    print(
        "  volume ratio at merger %.8f, E/E(m) %.8f"
        % (np.exp(vol @ (y - m)), pot(y, t)[0] / V)
    )
    print(
        "  two lowest eigenvalues in solve coordinates",
        ev[:2],
        "b curvature",
        wall_curvature(y),
    )
    print(
        "  gradient response to the rescaled coefficient and third derivative along null vector",
        slope,
        third,
    )
    print(
        "  null direction per unit log volume (seven log lengths, then the three shears)",
        (T @ u) / (vol @ u),
    )
    # Identify the colliding pair by following the minimum and saddle from c=0.
    M, S = m, s
    for r in [
        0,
        0.1,
        0.2,
        0.3,
        0.4,
        0.5,
        0.6,
        0.7,
        0.8,
        0.9,
        0.95,
        0.98,
        0.99,
        0.997,
        0.999,
        0.9999,
    ]:

        def solve(x, index):
            ans = root(
                lambda z: pot(z, r * t)[1], x, jac=lambda z: jac(z, r * t), tol=1.0e-10
            )
            z = ans.x
            assert max(abs(pot(z, r * t)[1])) < 2.0e-9
            H = jac(z, r * t)
            assert (np.linalg.eigvalsh(H) < 0).sum() == index and np.linalg.eigvalsh(
                np.dot(N.T, np.dot(H, N))
            )[0] > 0
            assert wall_curvature(z) > 0 and pot(z, r * t)[0] > 0
            return z

        M, S = solve(M, 0), solve(S, 1)
        ratio = (pot(S, r * t)[0] - pot(M, r * t)[0]) / B
        assert ratio > 0
        if r in [0, 0.5, 0.99, 0.9999]:
            print("  c/c_merge = %.4f, B/B0 = %.9g" % (r, ratio))
    assert ratio < 1.0e-5 and max(np.linalg.norm(M - y), np.linalg.norm(S - y)) < 0.003
    assert abs(c / (2.36e31 if which == "smooth bulk" else 3.69e4) - 1) < 0.002
    return c


if __name__ == "__main__":
    for name in ("smooth bulk", "wall winding"):
        a = run(name, 1450)
        b = run(name, 2200)
        assert abs(a / b - 1) < 0.002
        if name == "wall winding":
            phase=-2*b*(.10/.50)**7
            print("Seventh-order phase term at the formal wall merger, p_n ell_11 = 0.10",phase)
            assert abs(phase+.945)<.001
            print("This extrapolation keeps only one insertion.")
    print("Merger checks passed.")
