"""Check the least barrier in the fixed-sector reference potential.
See README.md for the path argument and the numerical bounds.
"""

import os

if not __debug__:
    raise RuntimeError("Leave assertions enabled.")
for name in (
    "OPENBLAS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
):
    os.environ[name] = "1"
from pathlib import Path
from math import ceil, comb
from functools import lru_cache
import numpy as np
from numpy.linalg import norm, eigvalsh
import sys

here = Path(__file__).resolve().parent
sys.path[:0] = [str(here), str(here.parent)]
import check_minimum as base
import taylor as w

images_at = lru_cache(None)(base.images)
pol = w.Polarization()
chart = np.loadtxt(Path(__file__).with_name("chart.txt"))
origin, A = chart[:, 0], chart[:, 1:]
assert np.linalg.cond(A) < 1.0e5
# Repeat with a narrower cylinder, finer subdivision and more windings.
alternate = "--cross-check" in sys.argv
large, side_cut, path_cut = (3650, 1550, 1200) if alternate else (3400, 1500, 1150)
half_width = 0.002 if alternate else 0.0025
ts = 0.15710990235598143
m = np.zeros(10)
a = np.eye(10)[0]
s = ts * a


def tree_terms(L, d, A, normval, sn):
    X, Y, U, V, F, W, Z = L
    x, y, u, v, f, w, z = A[:7]
    q = base.Q
    ell = 8 * q / U / V / F / Z
    h = 4 * F / X / Y
    sh = f - x - y
    sl = -u - v - f - z
    terms = [
        (h * h, 2 * sh, ()),
        (-2 * h * ell, sl + sh, ()),
        (ell**2, 2 * sl, ()),
        (8 * q / (3 * Z * (X * U) ** 2), -z - 2 * x - 2 * u, ()),
    ]
    for j in range(3):
        terms.append((ell**2, 2 * sl, (j, j)))
    for a, sa, p, sgn in [
        (q * 2 / 3 / X / V / W / Z, -x - v - w - z, (2, 0), -1),
        (q * 2 / 3 / Y / U / W / Z, -y - u - w - z, (2, 1), 1),
        (q * 79966 / X / Y / F / Z, -x - y - f - z, (0, 1), -1),
    ]:
        terms.extend(
            [
                (a * a, 2 * sa, ()),
                (2 * sgn * a * ell, sa + sl, p),
                (ell**2, 2 * sl, p + p),
            ]
        )
    return [
        (k / (4 * base.D_REF * normval), a - sn, [(d[j], A[j + 7]) for j in p])
        for k, a, p in terms
    ]


def jets(cut, y0, A, threshold, r, raw=False):
    """Fourth-order polynomial and tail of (E-threshold)/P. Set P=1 for raw."""
    w.RADIUS = r
    images = images_at(cut)
    xx = origin + A @ y0
    L = base.L_REF * np.exp(xx[:7])
    d = xx[7:]
    sn = -A[[0, 1, 2, 3, 6]].sum(axis=0)
    div = np.exp(-sum(xx[[0, 1, 2, 3, 6]]))
    if raw:
        sn = A[:7].sum(0)
        div = np.exp(sum(xx[:7]))
    # Sum in small blocks so a long winding list does not need huge moment arrays.
    wind = np.zeros((5, len(pol.directions)))
    rem = 0.0
    for i in range(0, images.shape[1], 25000):
        partial, err = w.winding_jet(
            images[:, i : i + 25000],
            L,
            d[2],
            A[9],
            div,
            A[2:7] + sn / 11,
            pol.directions,
        )
        wind += partial
        rem += err
    J = -wind
    pieces = tree_terms(L, d, A, div, sn) + [
        (-threshold * np.exp(sum(xx[:7])) / div, A[:7].sum(0) - sn, [])
    ]
    for k, h, fac in pieces:
        v, b = w.exponential_term(k, h, fac, pol.directions)
        J += v
        rem += b
    return pol.tensors(J), rem, div * np.exp(-sum(xx[:7]))


V = 0.066 if alternate else 0.068
R = 0.078
e = 1.0e-6
guard = 1.0e-9
sidx = [0, 1, 2, 3, 6]
p = -A[:7].sum(0) - A[sidx].sum(0)


def extrema(x, wt):
    return np.abs(wt[:, 0]) * x[0] + norm(wt[:, 1:], axis=1) * x[1]


def box(y, dt, r, raw=False):
    """Omitted winding bounds before tail(cut), and the b monotonicity test."""
    x = origin + A @ y
    d = extrema((dt, r), A)
    L = base.L_REF * np.exp(x[:7] - d[:7])
    wmax = abs(x[9]) + d[9]
    l = min(L[2:] / w.SHORT_MIN) * np.exp(-np.arcsinh(wmax / 2))
    # E weight for raw, F weight for rescaled
    h, h0 = (-A[:7].sum(0), -sum(x[:7])) if raw else (A[sidx].sum(0), sum(x[sidx]))
    mult = l ** (-11) * np.exp(h0 + abs(h[0]) * dt + norm(h[1:]) * r)
    # omitted L^-11 times exponential prefactor, first and second derivatives
    b = norm(A[9])
    D = norm(A[5] - A[4])
    K = max(norm(A[2:7], axis=1)) + b + wmax * D
    K2 = K * K + 2 * b * D + wmax * D * D
    g = norm(h) + 11 * K
    H = g * g + 11 * (3 * K * K + K2)
    # r3/ell - dx dy > 0 suffices for monotonicity in b^2
    U = base.L_REF * np.exp(x[:7] + d[:7])
    gap = 79966 * L[2] * L[3] / (8 * U[0] * U[1]) - (abs(x[7]) + d[7]) * (
        abs(x[8]) + d[8]
    )
    return mult * np.array([1, g, H]), gap


def tail(c):
    # The auxiliary lattice has staggered rectangular cells, volume prod(L).
    # Every cell around a point in the r-ball is in the (r+rho)-ball.
    rho = norm(w.SHORT_MIN) / 2
    b = 8 * np.pi**2 / (15 * np.prod(w.SHORT_MIN))
    return (
        11
        * base.CAS
        / base.D_REF
        * b
        * sum(comb(5, i) * rho ** (5 - i) * c ** (i - 11) / (11 - i) for i in range(6))
    )


def norms(h, k):
    return norm(h.reshape(10, -1), 2), norm(k.reshape(100, -1), 2)


def high2(rem, z):
    # Multilinear norm <= exp(n) times the diagonal norm. First term dominates.
    assert 1.5 * np.e * z / R < 1
    return rem / R**2 * 20 * np.exp(5) * (z / R) ** 3


def local(y, C, is_min):
    # Enclose a stationary point of E in radius e about the truncated one.
    (f, g, q, h, k), rem, fac = jets(large, y, A, C, R, True)
    assert abs(f) < 1.0e-9 and abs(fac - 1) < 1.0e-10
    n3, n4 = norms(h, k)
    b0, b1, b2 = box(y, e, e, True)[0] * tail(large)
    delta = 6 * n3 * e + 12 * n4 * e**2 + high2(rem, e) + b2 + guard
    H = eigvalsh(2 * q)
    gap = min(abs(H))
    ratio = (norm(g) + b1 + guard) / e / gap + delta / gap
    assert ratio < 1 and sum(H < 0) == int(not is_min)
    assert norm(g) < 1.0e-7
    dc = abs(f) + b0 + norm(g) * e + (max(abs(H)) + delta) * e**2 / 2 + guard
    print("root contraction, |energy error|, inertia gap", ratio, dc, gap, flush=True)
    # Compare F at the true energy, with its exact zero and vanishing gradient.
    (f, g, q, h, k), rem, P = jets(large, y, A, C, R)
    n3, n4 = norms(h, k)
    omitted2 = box(y, R, R)[0][2] * tail(large)
    dc2 = dc / P * np.exp(norm(p) * R) * norm(p) ** 2
    # At z*+d subtract value and linear part at z*. Cover |d| <= R-e.
    split = 0.003
    small = high2(rem, split + e) / 2
    large_err = (
        rem
        / R**2
        * (
            (1 + e / split) ** 5
            + (e / R) ** 5 * (R / split) ** 2
            + 5 * np.exp(5) * (e / R) ** 4 * R / split
        )
    )
    high = max(small, large_err)
    err = (
        n3 * (R + 3 * e)
        + n4 * (R**2 + 4 * e * R + 6 * e**2)
        + high
        + (omitted2 + dc2) / 2
        + guard
    )
    signs = [eigvalsh(q)[0]] if is_min else [eigvalsh(q[1:, 1:])[0], -q[0, 0]]
    print(
        "local quadratic margins before subtraction",
        np.array(signs),
        "cost",
        err,
        "high",
        high,
        "omitted2",
        omitted2,
        flush=True,
    )
    assert min(signs) > err
    return dc


def slabs(lo, hi, width):
    n = ceil((hi - lo) / (2 * width))
    for x1, x2 in zip(np.linspace(lo, hi, n + 1)[:-1], np.linspace(lo, hi, n + 1)[1:]):
        yield (x1 + x2) / 2, (x2 - x1) / 2 + 1.0e-13


def lower(t, dt, C, side, cut=side_cut):
    y = m + t * a
    r = np.hypot(dt, V)
    (f, g, q, h, k), rem, P = jets(cut, y, A, C, r)
    n3, n4 = norms(h, k)
    Q = q - np.eye(10) * (n3 * r + n4 * r * r + rem / r**2)
    btm = eigvalsh(Q[1:, 1:])[0]
    tilt = norm(g[1:]) + 2 * dt * norm(Q[0, 1:])
    rv = V if side or btm <= 0 else min(V, tilt / (2 * btm))
    b, gap = box(y, dt, V)
    v = (
        f
        - abs(g[0]) * dt
        + min(Q[0, 0], 0) * dt**2
        - tilt * rv
        + btm * rv**2
        - b[0] * tail(cut)
        - guard
    )
    return v, gap


def walls(dm, ds):
    lo = -0.07
    hi = ts + e
    join = 0.034
    assert np.hypot(join, V) + 2 * e < R and V + 2 * e < R
    side = np.array(
        [lower(t, dt, Vs + ds, True) for t, dt in slabs(lo, hi, half_width)]
    ).min(0)
    cap = lower(lo, 0, Vs + ds, False)
    floor = [
        min(lower(t, dt, Vm + dm, False)[0] for t, dt in slabs(l, r, half_width))
        for l, r in [(lo, -join), (join, hi)]
    ]
    print(
        "side and b gap, low cap and b gap, floor on either side of minimum",
        side,
        np.array(cap),
        np.array(floor),
        flush=True,
    )
    assert min(*side, *cap, *floor) > 0


def upper(t, dt, C, cut=path_cut):
    y = m + t * a
    r = np.hypot(dt, e)
    (f, g, q, h, k), rem, P = jets(cut, y, A, C, r)
    n3, n4 = norms(h, k)
    return (
        f
        + abs(g[0]) * dt
        + norm(g[1:]) * e
        + max(0, q[0, 0]) * dt**2
        + 2 * norm(q[0, 1:]) * dt * e
        + max(0, eigvalsh(q[1:, 1:])[-1]) * e**2
        + n3 * r**3
        + n4 * r**4
        + rem
        + guard
    )


def outwards(dm, ds):
    # Cover the segment joining the minimum to (0,v_s), then through s.
    # The local comparison covers |t-ts| <= .06 along v=v_s.
    join = 0.06
    assert join + 2 * e < R
    res = [
        max(upper(t, dt, Vs - ds) for t, dt in slabs(l, r, d))
        for l, r, d in [
            (-e, ts - join, 0.004),
            (ts + join, 0.5, 0.004),
            (0.5, 2, 0.012),
        ]
    ]
    end = upper(2, 0, Vm - dm)
    print(
        "upper comparison along exit, then endpoint relative to minimum",
        np.array(res),
        end,
        flush=True,
    )
    assert max(*res, end) < 0
    # At t=2 we may continue by uniform dilation. Each individual classical
    # monomial then decreases in absolute value, and the winding term is negative.
    y = m + 2 * a
    x = origin + A @ y
    L = base.L_REF * np.exp(x[:7])
    d = x[7:]
    terms = tree_terms(L, d, A, np.exp(x[:7].sum()), A[:7].sum(0))
    upper_tree = sum(
        abs(c)
        * np.exp(norm(h[1:]) * e)
        * np.prod([abs(b) + norm(j[1:]) * e for b, j in fac])
        for c, h, fac in terms
    )
    print(
        "sum of absolute tree terms at join to uniform dilation", upper_tree, flush=True
    )
    assert upper_tree + guard < Vm - dm


def direct(y, cut):
    value, grad = base.value_gradient(np.r_[origin + A @ y, 0.0], images_at(cut))
    return value, A.T @ grad[:10]


def verify_images(cut):
    """Check coverage in integer arithmetic, in units of 1/12 of a length."""
    lengths = w.SHORT_MIN.astype(np.int64)
    j = images_at(cut)
    q = np.rint(12 * j).astype(np.int64)
    assert np.max(abs(q - 12 * j)) < 1.0e-9
    assert len(np.unique(q.T, axis=0)) == j.shape[1]
    for i in (0, 1, 3, 4):
        assert np.all((q[i] > 0) & (q[i] % 12 == 6))
    assert np.all((q[2] + 5 * (q[3] // 6)) % 12 == 6)
    limit = (12 * cut) ** 2
    assert np.all(np.sum((q * lengths[:, None]) ** 2, axis=0) <= limit)

    # The signs of u,v,z,s were folded. Count by sorted u,v,z sums
    # and enumerate the unbounded-sign tilted fibre coordinate separately.
    def positive(i):
        return np.arange(6, 12 * cut // lengths[i] + 1, 12, dtype=np.int64)

    a, b, c = [(lengths[i] * positive(i)) ** 2 for i in (0, 1, 4)]
    sums = np.sort((a[:, None, None] + b[None, :, None] + c[None, None, :]).ravel())
    W = 12 * cut // lengths[2]
    total = 0
    for s in positive(3):
        f = np.arange(-W, W + 1)
        f = f[(f + 5 * (s // 6)) % 12 == 6]
        total += np.searchsorted(
            sums, limit - (s * lengths[3]) ** 2 - (f * lengths[2]) ** 2, side="right"
        ).sum()
    assert total == j.shape[1]
    print(
        "Winding cutoff",
        cut,
        "representatives",
        int(total),
        "each with multiplicity 16",
    )


def compare(y, cut, C, r, raw):
    # Independent direct potential/gradient versus the polynomial, also off axis.
    (f, g, q, h, k), rem, P = jets(cut, y, A, C, r, raw)
    v, j = direct(y, cut)
    slope = np.zeros(10) if raw else p
    assert abs(f * P + C - v) < guard and norm((g + f * slope) * P - j) < guard
    for z in np.random.default_rng(17).normal(size=(6, 10)):
        z *= 0.8 * r / norm(z)
        t = (
            f
            + g @ z
            + z @ q @ z
            + np.einsum("ijk,i,j,k", h, z, z, z)
            + np.einsum("ijkl,i,j,k,l", k, z, z, z, z)
        )
        exact = (direct(y + z, cut)[0] - C) / (P * np.exp(slope @ z))
        assert abs(exact - t) < rem * (norm(z) / r) ** 5 + guard * max(1, abs(exact))


def check_chart():
    """Recover the centers and axes from the same extrema used in section 5.6.

    The saved chart fixes the region for the two comparisons. The sign tests
    below allow shifts of the stationary points due to the infinite winding tail.
    """
    from model import T, origin as offset
    from response import ref

    ym, ys = ref(3400)[:2]
    assert abs(ts - (ym[0] - ys[0]) / 0.72) < 1.0e-7
    assert norm(origin - (offset + T @ ym)) < 1.0e-7
    assert norm(origin + A @ s - (offset + T @ ys)) < 1.0e-7
    assert norm(A[:, 1:] - T[:, 1:]) < 1.0e-12
    print("The cylinder uses the same minimum and saddle as the volume calculation.")


if __name__ == "__main__":
    check_chart()
    for cutoff in [path_cut, side_cut, large]:
        verify_images(cutoff)
    Vm = direct(m, large)[0]
    Vs = direct(s, large)[0]
    print("Truncated values E(m0), E(s0)", Vm, Vs)
    print("Length ratios at the two centers", np.exp((A @ s)[:7]))
    compare(m, 1500, Vm, 0.03, True)
    compare(s, 1500, Vs, 0.03, False)
    compare(0.08 * a + np.r_[0, np.full(9, 0.01)], 1500, Vs, 0.03, False)
    # Tangent to the local minimum at fixed volume, normalized by d log(volume).
    H = jets(large, m, A, Vm, R, True)[0][2]
    vol = A[:7].sum(0)
    tangent = np.linalg.solve(H, vol)
    print(
        "Initial change per log volume, seven log lengths then shears",
        (A @ tangent) / (vol @ tangent),
    )
    dm = local(m, Vm, True)
    ds = local(s, Vs, False)
    walls(dm, ds)
    outwards(dm, ds)
    B = np.array([(Vs - ds) / (Vm + dm) - 1, (Vs + ds) / (Vm - dm) - 1])
    vol = A[:7].sum(0)
    Q = np.exp(vol @ s + np.array([-1, 1]) * 2 * e * norm(vol))
    print("B / V(m) interval", B)
    print("Volume ratio interval", Q)
    assert np.max(abs(B - 1.0155)) < 0.00005 and np.max(abs(Q - 2.1945)) < 0.00005
    print("All comparisons passed (ordinary floating point).")
