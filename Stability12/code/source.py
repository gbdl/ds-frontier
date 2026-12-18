"""Uniform estimates for the localized Poisson solution and its mean derivatives."""

from means import *
from itertools import combinations


# Nonnegative Taylor coefficients. The variable t denotes a unit step in y.
def jet(x, y=0, z=0):
    return S([B(str(x)), B(str(y)), B(str(z)) / 2])


P = jet(".0024", ".010", ".040")
M = jet(".104", ".11", ".14")
Wm = jet(".0017", ".004", ".016")
T = jet(".099", ".10", ".10")
fit = B(".008") * (2 * t).exp()
delta = fit * P * M / 4
G = jet(".032", ".60", "12")  # rms |grad h| / k, bare Poisson solution
low = B(".89")
high = B("1.03")
K = jet("1.03", 5, 300)  # peak bounds
Kinc = K - high
Kinv = 1 / (low - Kinc)
mean = B("1.2e-10") * (9 * t).exp()  # wall mean minus 1
mi = 1 / (1 - mean)
off = B(".00011") * jet(1, 11, 180)  # off-x, also wall trace
tail = B("5e-7") * (2 * t).exp()
res = off + tail + delta  # rms fit residual, bulk or wall
xres = tail + delta
krms = B(".0035") * (2 * t).exp() + off + delta  # K-1
wf = (krms + mean) * mi  # wall fit minus 1, rms
wfpeak = K * mi  # wall fit, peak
J = res * res * Kinv  # weighted variance
Jerr = mean * mi + J * mi**2  # multiplier minus 1, bulk or wall


def test_source():
    # Common coordinate density, initially radial in balls of proper radius
    # 7..16, with peak/mean <= 63/8. First bound h at the center for
    # uniform radius 16 by integrating the heat kernel Fourier envelope.
    c = 32 * q / (X * Y * U * V * Z)
    pi = B.pi()
    cap = q * 15 / (8 * pi * pi * 16**5)
    top = B(135000)

    def long(root, stretch):
        A = [l * stretch / (4 * pi.sqrt()) for l in (X, Y, U, V, Z)]
        ans = B(0)
        for n in range(1, 6):
            integral = (
                2 * (top / root).log()
                if n == 2
                else 2 * (top ** (2 - n) - root ** (2 - n)) / (2 - n)
            )
            ans += sum(prod(group) for group in combinations(A, n)) * integral
        ans += (prod(1 + x / top for x in A) - 1) / (2 * k / stretch) ** 2
        return c * stretch**5 * ans

    heat = 64 * cap + long(B(8), B(1))
    reference_pole = 5 * pi / (2 * 16**3)
    pole = 5 * pi * B("3.46") / (2 * 7**3)
    assert (B(63) / 8) ** 3 < B("3.46") ** 5
    offset = 32 * (8 * pi * pi * 16**5 / 15) / (X * Y * U * V * Z) * (pole + reference_pole)
    minus = heat + pole + offset
    plus = heat + reference_pole + offset
    # Split differentiated heat integral at time 4. For large time use
    # the integrated Gaussian envelope starting at time 2.
    stretch = (B("2.38") * radius).exp()
    capmax = cap * B(63) / 8 * (B(16) / 7) ** 5 * (6 * radius).exp()
    lg = long(B(2).sqrt(), stretch)
    # l'=Dl, l''=El. Bounds on operator and Frobenius norms.
    assert B("2.38") + 2 * (B(".021") + B(".001") * 5) < B("2.5")
    assert B("2.38") ** 2 + 2 * (2 * B(".021") * B("1.32") + B(".001") * 8) < 6
    assert (B("3.5") ** 2 + 2 * B(".026") ** 2).sqrt() < 4
    assert max(abs(x) for x in angles[:3]) + B(".021") * radius < B(".001")
    # L1 bounds on the first two Gaussian derivatives <= 6, 300.
    # On the long piece |lambda'|/lambda<=5, |lambda''|/lambda<=25.
    d1 = 4 * capmax * (6 + 6) + lg * (6 + 5 * 2)
    d2 = 4 * capmax * (36 + 72 + 300) + lg * (36 + 2 * (60 + 25) + 25 * 6)
    assert d1 + delta[1] < 5 and d2 + 2 * delta[2] < 300
    assert 1 - minus - d1 * radius - delta[0] > low and 1 + plus + d1 * radius + delta[0] < high
    # Bound the rms gradient by the Poisson energy identity.
    assert minus > plus
    gs = (c * (6 * radius).exp() * (minus + d1 * radius)).sqrt() * stretch / k
    assert gs < G[0]
    assert G[0] * (11 + 5) < G[1] and G[0] * (180 + 2 * 11 * 5 + 25) < 2 * G[2]
    assert gs * (Y / (2 * X) + k * Z) * stretch**2 < off[0]
    assert c * X**2 * (2 * radius).exp() / 48 < fit[0]
    assert c * X**2 * (2 * radius).exp() / 48 / B(5).sqrt() < B(".0035")
    assert 2 * c / (4 * k * k * 10000) * (2 * radius).exp() < tail[0]
    assert c * Z**2 / 48 * (9 * radius).exp() < mean[0]
    show("Peak h derivative bounds, rms gradient", [d1, d2, gs])

    # Slice rms at fixed x. At most sixteen radius-16 balls meet the slice.
    # Changing the radial regulator at the center affects only these balls
    # and the global zero-mean constant. On the wall it affects only the latter.
    frac = 16 * (pi**2 / 2) * 16**4 / (Y * U * V * Z)
    assert Z / 4 > 16 and X / 2 > 32
    slice_K = heat + offset + (pole + reference_pole) * frac.sqrt() + d1 * radius + delta[0]
    assert slice_K + fit[0] < B(".029")
    show("Slice rms bound on the fit residual", slice_K + fit[0])

    # Same argument with x AND y fixed. Only eight balls intersect.
    frac_xy = 8 * (4 * pi / 3) * 16**3 / (U * V * Z)
    assert Y / 2 > 32
    slice_xy = heat + offset + (pole + reference_pole) * frac_xy.sqrt() + d1 * radius + delta[0]
    # On the wall the radius-16 balls never intersect. For a residual
    # relative to the wall x mean use twice the pointwise deviation.
    assert slice_xy + fit[0] < B(".043")
    assert 2 * (heat + offset + d1 * radius + delta[0]) < B(".043")
    show("xy slice rms cap, bulk", slice_xy + fit[0])

    # For the extra wall block, bound the peak gradient of K*. On
    # 0<v<4 use Gaussian L1, and for v>=4 use sqrt(lambda)exp(-2lambda)<=1.
    gpk = (4 * (B(5) / 2).sqrt() * capmax + lg) * stretch / k + 2 * delta[0]
    assert gpk < 100000
    assert heat + offset + d1 * radius + delta[0] + B("5e-7") < B(".020")
    show("Peak gradient cap in k units", gpk)
