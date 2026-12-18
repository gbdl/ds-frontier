"""Enumerate momentum orbits and bounds for a unit profile gradient."""

from means import B, X, Y, U, V, Z, F as length_t, W, angles, show
from fractions import Fraction as F
from itertools import combinations
from math import floor, isqrt


def axis_signs():
    # For n_y=0 use glide B on (y,u,v,t,s). For n_x=0 use glide
    # A on (x,v,u,t,s). Either way, identical multiset of signs.
    g = [-1, 1, -1, -1, -1]
    return (
        [1]
        + [1] * 3
        + [i * j for i, j in combinations(g[:3], 2)]
        + [1] * 3
        + [i * j for i in g[3:] for j in g[:3]]
        + [i * j for i, j in combinations(g, 2)]
        + [i * j for i in (1, -1) for j in g]
    )


def disks():
    # Squared radius in ky units. Exact rational comparison at the
    # neutral vertical threshold. For the round physical cutoff use
    # both endpoints of a rational enclosure of pi.
    yf = F("8276.37389")
    ft, ws, d = F("1243.52175"), F("93.2368359"), F("-.000603953")

    def vert(i, j):
        return yf**2 * ((i / ft) ** 2 + ((j + F(5, 6) * i) / ws - d * i / ft) ** 2)

    first = vert(1, -1)
    assert min(vert(i, j) for i in range(3) for j in range(-4, 5) if i or j) == first
    assert (3 * yf / ft) ** 2 > first and (yf / ws) ** 2 > first
    pi1 = F("3.14159265358979323846264")
    pi2 = pi1 + F(1, 10**23)

    def arb(f):
        return B(f.numerator) / f.denominator

    assert arb(pi1) < B.pi() < arb(pi2)
    for actual, rational in [(Y,yf), (length_t,ft), (W,ws), (angles[2],d)]:
        assert (actual - arb(rational)).contains(0)
    ky = 2 * B.pi() / Y
    first_k = arb(first).sqrt() * ky
    assert min(2 * B.pi() / a for a in (U, V, Z)) > first_k
    show("Vertical threshold in ky and inverse Planck units", [arb(first).sqrt(), first_k])
    # First scalar Landau level in the unprojected homogeneous Nil metric.
    # Delta(|q|^2/ky^2)=4*Y/(2*pi*X) for |n_t|=1.
    dx = F("1682355.29")
    # No ordinary x,y wave lands on this boundary. The counts thus
    # also apply if the vertical momentum is strictly excluded.
    assert all((m * yf / dx)**2 + n*n < first for n, m in enumerate(lattice(first)))
    yield "vertical", first, first
    yield "cover scalar", first + 2 * yf / (pi2 * dx), first + 2 * yf / (pi1 * dx)
    yield "16.25 ky", F(65, 4) ** 2, F(65, 4) ** 2
    yield "0.10 / ell11, xy sector only", (yf / (20 * pi2)) ** 2, (yf / (20 * pi1)) ** 2


def lattice(h2):
    ratio = F("1682355.29") / F("8276.37389")
    assert (X / Y - B(ratio.numerator) / ratio.denominator).contains(0)
    return [isqrt(floor(ratio**2 * (h2 - n * n))) for n in range(isqrt(floor(h2)) + 1)]


def modes(name, h2, higher):
    top = lattice(h2)
    assert top == lattice(higher)
    counts = []
    warps = []
    # Cover peak by the indefinitely extended x rows, using integrals.
    point = B.pi() ** 2 / 3
    size = 0
    for n, mx in enumerate(top):
        if n == 0:
            counts.append(sum((mx + (i == -1)) // 2 for i in axis_signs()))
            warps.append(mx // 2)
            size += 2 * mx
        else:
            counts.append(36 * mx + axis_signs().count((-1) ** n))
            warps.append(mx + (n % 2 == 0))
            size += 2 * (2 * mx + 1)
            a = n * X / Y
            point += 2 * (1 / a**2 + B.pi() / a)
    # Independent projection by character of stabilizers.
    trace = 2 * ((-(top[0] % 2)) - ((len(top) - 1) % 2))
    assert 4 * sum(counts) == 36 * size + 10 * trace
    assert 4 * sum(warps) == size + trace
    print("cutoff", name, "axis maxima", top[0], len(top) - 1)
    print("KK, physical (+12), warp", sum(counts), 12 + sum(counts), sum(warps))
    peak = 1 + isqrt(size)
    show("Amplitude cap, derivative cap", [point.sqrt(), peak])
    assert point < 4 and peak <= 3400
    return (len(top) - 1) // 2, peak
