"""Small homogeneous calculation in the rescaled coordinates y. Arb throughout."""

from winding import inputs, B, ctx, multi
from flint import arb_series as S
from math import factorial as fac, prod
from functools import lru_cache

ctx.cap = 5
L, Lref, angles, D, Cas, scale = inputs()
X, Y, U, V, F, W, Z = L
k = 2 * B.pi() / X
u = D.sqrt() * Lref[0] / (2 * B.pi())
Q = scale * k * k / D
q = (2 * B.pi()) ** 3
a = 4 * F / (X * Y * k)
ell = 8 * q / (U * V * F * Z * k)
r1 = 2 * q / (3 * X * V * W * Z * k)
r2 = 2 * q / (3 * Y * U * W * Z * k)
r3 = q * 79966 / (X * Y * F * Z * k)
w0 = 2 * (2 * q / (3 * Z)).sqrt() / (X * U * k)
w1 = 8 * (2 * q / Z).sqrt() / (X * Y * k)
R = [list(map(B, line.split())) for line in open("scales371.txt")]
assert len(R) == 11 and all(len(row) == 11 for row in R)
radius = B(".00010")
t = S([0, 1])


def norm(x):
    return sum(z.abs_upper() ** 2 for z in x).sqrt()


def rate(*weights):
    return norm([sum(w * z for w, z in zip(weights, col)) for col in zip(*R)])


def mult(ijk):
    return fac(len(ijk)) // prod(fac(ijk.count(i)) for i in set(ijk))


def tensor(f, m):
    return sum(mult(i) * f(i).abs_upper() ** 2 for i in multi(range(11), m)).sqrt()


def show(label, x):
    print(label, *(float(z) for z in (x if isinstance(x, (tuple, list)) else [x])), flush=True)


def test_means(mom):
    # The columns of R are arbitrary changes of units. Verify invertibility
    # and upper bounds on the map back to the physical coordinates.
    from flint import arb_mat

    assert not arb_mat(R).det().contains(0)
    assert norm([v for row in R[:10] for v in row]) < B("3.5")
    assert norm(R[10]) < 8 and all(z == 0 for z in R[10][1:])
    assert all(row[0] == 0 for row in R[:10])
    assert max(map(norm, R[:7])) < B("2.38")
    assert max(map(norm, R[2:7])) < B("1.32")
    assert max(map(norm, R[7:10])) < B(".021")
    assert rate(1, 1, 1, 1, 1, 1, 1) < 7 and rate(3, 1, 1, 1, 1, 1, 1) < 12
    assert rate(1, 1, 1, 1, 0, 0, 1) < 6 and rate(1, -1, -1, -1, 0, 0, -1) < 2
    assert rate(-1, -1, -1, -1, 0, 0, 1) < 9
    assert rate(0, -1, 0, 0, 1) < 1 and rate(1, 0, -1, -1, -1, 0, -1) < 1
    assert rate(1, 1, -1, -1, -2, 0, -1) < B(".021")
    assert rate(0, 0, 0, -1, 0, -1, -1) < 3 and rate(1, -1, -1, 0, 0, -1, -1) < 3
    assert rate(0, -1, 0, 0, -1, 0, -1) < 3
    assert rate(0, 0, -1, 0, 0, 0, -B(1) / 2) < 2 and rate(0, -1, 0, 0, 0, 0, -B(1) / 2) < 2
    assert Q * (12 * radius).exp() / 4 < 136000 and Q * (12 * radius).exp() * u / 4 < 185
    assert Q * (-12 * radius).exp() * u * u > B(".995")

    # Rescale squared winding lengths relative to center. Only six monomials
    # occur. Integrate their powers using the moments, retaining signed terms.
    @lru_cache(None)
    def line(indices):
        x, y, U1, V1, f, w, z, dx, dy, dw, b = [sum(row[i] for i in indices) * t for row in R]
        a1 = a * (f - y).exp()
        l = ell * (x - U1 - V1 - f - z).exp()
        h, j, g = angles[0] + dx, angles[1] + dy, angles[2] + dw
        P = [
            r3 * (1 + 16 * b * b / 79966) * (-y - f - z).exp() - l * h * j,
            l * h,
            r1 * (-V1 - w - z).exp() - l * g * h,
            a1 - l,
            -l * j,
            l * g,
            r2 * (x - y - U1 - w - z).exp() + l * g * j,
        ]
        wall = [w0 * (-U1 - z / 2).exp(), w1 * b * (-y - z / 2).exp()]
        tree = Q * (-2 * x).exp() * sum(v * v for v in P + wall) / 4
        sh = g * w.exp() - angles[2] * f.exp()
        factors = [(2 * v).exp() - 1 for v in (U1, V1, f, w, z)]
        factors[3] += sh * sh
        factors.append(2 * f.exp() * sh)
        # Coefficients of (1+s)^(-11/2) through cubic order.
        pol = [1, -B(11) / 2, B(11 * 13) / 8, -B(11 * 13 * 15) / 48]
        wind = sum(
            weight * mult(key) * pol[len(key)] * prod(factors[i] for i in key)
            for key, weight in mom.items()
        )
        return (tree - wind) * (-x - y - U1 - V1 - f - w - z).exp()

    def deriv(ids):
        # Polarize a degree-m Taylor coefficient by m forward differences.
        from itertools import combinations

        m = len(ids)
        return sum(
            (-1) ** (m - n) * line(key)[m] for n in range(1, m + 1) for key in combinations(ids, n)
        )

    slope = tensor(deriv, 1)
    err = tensor(lambda ij: deriv(ij) - int(ij[0] == ij[1]), 2)
    cubic = tensor(deriv, 3)
    show("Finite-sum center gradient, Hessian error from identity, cubic norm", [slope, err, cubic])
    # Tail of the unfolded affine lattice. Physical lengths exceed template
    # lengths. Use equal-volume axis-aligned cells in rows shifted along F.
    assert min(l / m for l, m in zip(L[2:], [158, 106, 1150, 81, 177])) * (1 - abs(angles[2])) > 1
    assert norm(L[2:]) / 2 < 660
    tail = (
        scale
        * Cas
        / D
        * 11
        * (8 * B.pi() ** 2 / 15)
        * (1 + B(660) / 4200) ** 5
        / (6 * B(4200) ** 6 * prod(L[2:]))
    )
    # Uniform directional derivative bounds in the ball (also mixed).
    wind = (7 * t).exp() * (2 - (3 * t).exp()) ** (-B(11) / 2)
    assert (mom[()] + tail) * (7 * radius).exp() * (2 - (3 * radius).exp()) ** (-B(11) / 2) < B(
        "1.1"
    )
    assert abs(angles[2]) + B(".021") * radius < B(".001")
    # Majorize component jets at ANY point in the ball. Preserve the
    # cancellation in a-l by factoring out the common exponential.
    v = t + radius
    A = a * v.exp()
    l = ell * v.exp()
    det = v.exp() * (abs(a - ell) + ell * ((B(".021") * v).exp() - 1))
    h, j, g = [abs(z) + B(".021") * v for z in angles[:3]]
    E = (3 * v).exp()
    P = [
        r3 * (1 + 16 * (8 * v) ** 2 / 79966) * E + l * h * j,
        l * h,
        r1 * E + l * g * h,
        det,
        l * j,
        l * g,
        r2 * E + l * g * j,
    ]
    M = [l] + P[4:]
    # Additional homogeneous scalar e, with energy e^2/2 in the
    # homogeneous comparison. Its mismatch is orthogonal to the others.
    P.append((2 / Q).sqrt() * (6 * v).exp() * v)
    wall = [w0 * (2 * v).exp(), w1 * 8 * v * (2 * v).exp()]
    tree = Q * (12 * v).exp() * sum(z * z for z in P + wall) / 4
    for group, caps in [
        (P, [".0024", ".010", ".040"]),
        (M, [".104", ".11", ".14"]),
        (wall, [".0017", ".004", ".016"]),
        ([A], [".099", ".10", ".10"]),
    ]:
        jets = [norm([fac(i) * e[i] for e in group]) for i in range(3)]
        show("Uniform field derivative bounds", jets)
        assert all(z < B(m) for z, m in zip(jets, caps))
    finite_slope, tail_slope = slope, tail * wind[1]
    slope += tail_slope
    err += tail * wind[2] * 2
    cubic += tail * wind[3] * 6
    fourth = 24 * (tree[4] + B("1.1") * wind[4])
    floor = 1 - err - radius * cubic - radius**2 * fourth / 2
    show(
        "Winding value tail, full gradient, fourth derivative bound, homogeneous floor",
        [tail, slope, fourth, floor],
    )
    assert err < B("1e-5")
    assert slope < B("4e-7") and floor > B(".98")
    assert line((0,))[0] - tail > B(".001")
    return finite_slope, tail_slope, slope
