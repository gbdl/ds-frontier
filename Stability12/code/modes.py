"""Enumerate momentum orbits and bounds for a unit profile gradient."""

from means import B, X, Y, U, V, Z, F as length_t, W, angles, show
from fractions import Fraction as F
from itertools import combinations
from math import floor, isqrt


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
    yield "vertical", first, first
    factor = F(12,100)*yf/2
    yield "0.12", (factor/pi2)**2, (factor/pi1)**2
