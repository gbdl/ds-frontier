"""Optional independent exact tests. Standard library only.
Check the derivative symbol as a polynomial identity for all wavevectors.
This tests the unweighted symbol used in the proof, not the full Hessian.
"""

from itertools import combinations, product
from fractions import Fraction as F
from collections import defaultdict


def wedge(a, b):
    c = defaultdict(int)
    for i, x in a.items():
        for j, y in b.items():
            if set(i).isdisjoint(j):
                c[tuple(sorted(i + j))] += (-1) ** sum(k > l for k in i for l in j) * x * y
    return dict(c)


def dual(a, dim):
    b = {}
    for i, x in a.items():
        j = tuple(k for k in range(dim) if k not in i)
        b[j] = (-1) ** sum(k > l for k in i for l in j) * x
    return b


def dot(a, b):
    return sum(x * b.get(i, 0) for i, x in a.items())


def column(a, tag):
    return {(tag, i): x for i, x in a.items()}


def gram(vectors):
    for i, (v, n) in enumerate(vectors):
        assert dot(v, v) == n
        for w, _ in vectors[:i]:
            assert dot(v, w) == 0


basis = [{(i,): 1} for i in range(7)]


def symbol(x, y):
    q = {(0,): x, (1,): y}
    q2 = x * x + y * y
    perp = [{(0,): -y, (1,): x}, basis[2], basis[3], basis[5], basis[6]]
    # Project the relative flux to 0,1,2 wrapped legs. In each one-leg
    # block take the dual of the horizontal 3-form to compare with dw.
    cols = [(column(q, ()), q2)]
    for a, b in combinations(perp, 2):
        c = wedge(a, b)
        dg = wedge(wedge(q, c), basis[4])
        fib = tuple(i for i in next(iter(dg)) if i >= 5)
        horiz = {tuple(j for j in i if j < 5): v for i, v in dg.items()}
        cols.append((column(dual(horiz, 5) if len(fib) < 2 else horiz, fib), q2 * dot(c, c)))
    for i in (5, 6):
        for a in perp[:3]:
            cols.append((column(wedge(q, a), (i,)), q2 * dot(a, a)))
    gram(cols)
    # Test both wall duality signs including the factor sqrt(2).
    for sign in (-1, 1):
        wall = []
        for a in perp[:3]:
            f = wedge(q, a)
            g = defaultdict(int, f)
            for i, v in dual(f, 4).items():
                g[i] += sign * v
            wall.append((g, 2 * q2 * dot(a, a)))
        gram(wall)
    # Wall square identity for a NON-simple two-form with nonzero F^F.
    f = wedge(basis[0], basis[2]) | wedge(basis[1], basis[3])
    assert dot(f, dual(f, 4)) == wedge(f, f)[(0, 1, 2, 3)] != 0


def counts(lam):
    # Count invariants by the trace of the group averaging projector.
    # The identity fixes all waves. AB fixes no nonzero wave. A fixes
    # only pure y, B only pure x. On each axis the tangent triplet has
    # trace -1, two fibres -2, z +1. For trace-free b on 3 + z (no
    # off-diagonal z) the trace is ((-1)^2+3)/2 + 1 - 1 = 2.
    # eta, b, d, w, c, Cartan traces respectively:
    tr = 1 + 2 + 3 + (-2) * (-1) + ((-3) ** 2 - 5) // 2 + 0
    nphys = nwarp = 0
    for m, n in product(range(-460, 461), range(-2, 3)):
        if not (0 < m * m + ratio**2 * n * n <= (lam * ratio) ** 2):
            continue
        phase = 0 if m * n else (1 if (m + n) % 2 == 0 else -1)
        nphys += 36 + tr * phase
        nwarp += 1 + phase
        if m >= 0 and n >= 0 and lam == F(9, 4):
            symbol(m * ratio.denominator, n * ratio.numerator)
    assert nphys % 4 == nwarp % 4 == 0
    return 11 + nphys // 4, nwarp // 4


# Independent Christoffel contraction at a point in h-orthonormal
# coordinates. Polarize the quadratic identity on a complete basis.
def curvature():
    I = range(5)
    axes = [(i, j, k) for i in range(4) for j in range(4) for k in range(j, 4)]
    for vector in [(a,) for a in axes] + list(combinations(axes, 2)):
        H = defaultdict(int)
        for i, j, k in vector:
            H[i, j, k] = H[i, k, j] = 1
            if j == k:
                H[i, 4, 4] -= 1

        def g(i, j, k):
            return H[j, i, k] + H[k, i, j] - H[i, j, k]  # 2 Gamma

        raw = compact = 0
        for i, j, k in product(I, repeat=3):
            raw += 2 * H[i, j, k] * g(i, j, k) - g(i, j, k) * g(k, j, i)
            compact += -H[i, j, k] ** 2 + 2 * H[i, j, k] * H[j, i, k]
        assert raw == compact


def wall():
    # Linear and quadratic changes in the tangential four-form. Test
    # Bianchi closure against the differentiated normal transgression,
    # and the opposite endpoint values with the physical HW scaling.
    kz = F(3, 4000)
    w0 = wedge(basis[0], basis[2])
    da = wedge(basis[1], basis[3]) | wedge(basis[0], basis[5])
    for top, normal, mult in ((wedge(w0, da), wedge(da, w0), 2), (wedge(da, da), wedge(da, da), 1)):
        assert any(top.values())
        for key, v in top.items():
            lo = kz * mult * v / 8
            hi = -lo
            assert (hi - lo) * 2 / kz + mult * F(normal[key], 2) == 0
    # Unit determinant base, anisotropic wall frame. Polarize the
    # identity for all horizontal two-forms.
    scales = [F(i, 3) for i in (1, 2, 4, 5)]
    det = scales[0] * scales[1] * scales[2] * scales[3]
    ids = list(combinations(range(4), 2))
    for terms in [(a,) for a in ids] + list(combinations(ids, 2)):
        f = {a: 1 for a in terms}
        e = {a: scales[a[0]] * scales[a[1]] for a in terms}
        d = dual(e, 4)
        proj = {a: e.get(a, 0) - d.get(a, 0) for a in ids}
        assert dot(proj, proj) / 2 / det == dot(e, e) / det - wedge(f, f).get((0, 1, 2, 3), 0)


ratio = F("1682355.29") / F("8276.37389")
if not __debug__:
    raise SystemExit("Enable assertions")
curvature()
wall()
# Every entry of the symbol Gram difference is a polynomial of degree
# <=4 in x,y (at most one perpendicular leg and one derivative per
# column). A 5 by 5 grid therefore checks the identity exactly.
for x, y in product(range(1, 6), repeat=2):
    symbol(x, y)
# Regression to the two smaller disks including their original 11 means.
for lam, target in [(F(5, 4), (10068, 279)), (F(9, 4), (30516, 847))]:
    got = counts(lam)
    assert got == target
    print(lam, "projector trace:", got)
print("Exact symbol, wall lift, duality and curvature checks passed.")
