"""Bounds on the second variation and its change with the profiles."""

from source import *

eps = B(".0003")
assert rate(1, -1) < B("2.1") and (B("2.1") * radius).exp() < 1 + eps
Dmax = (1 + eps) * (B("2.1") * t).exp()
assert rate(-1, 0, 0, 0, 0, 0, 1) < 2
lift = B(".00010") * (2 * t).exp()  # k Z / 8
assert k * Z / 8 * (2 * radius).exp() < lift[0]
pm = (1 + fit) * P
h = M + pm
tw = T + fit * P
wm = wfpeak * Wm
# full gradient now needed, including delta K
gs = G + 2 * delta
data = [Kinv, K, pm, h, tw, wm, gs, Dmax, lift]
vals = [x[0] for x in data]


def majorant(s, inv, high, pm, h, tw, wm, gs, D, lift, peak, fixed=False):
    """All powers of profiles, with optional mean derivatives in the inputs."""
    L = 1 if fixed else 1 + 2 * s
    inv = inv / (1 - 2 * s * inv)
    e = (B("1.42") * s).exp()
    frame = (3 * s).exp()
    # Tangential wall curl and four-form, normal lift of CS transgression.
    curl = (D + tw) * s
    tang = lift * (2 * wm * curl + 3 * (peak * D + 2 * tw) * s * curl)
    dg = (D + 2 * tw + wm) * s + s * curl + tang
    rotated = frame * dg
    shape = L * e**3 * D * s
    trace = L * e * B(".71") * D * s
    trans = L * inv * (e * (D * s + h * s + rotated) + 2 * (e - 1) * gs)
    wrapped = L * inv * (pm + (frame - 1) * (tw + h) + frame * (D * s + rotated))
    two = L * (4 * s).exp() * dg
    wall = L * inv * (wm + B("1.42") * ((frame - 1) * wm + frame * (1 + 2 * s) * curl))
    squares = [shape, trace, trans, wrapped, two, wall]
    N = sum(x * x for x in squares) / 4
    # Algebraic unimodular curvature term, and integrated divergence.
    N += B(".75") * L**2 * e**10 * (D * s) ** 2
    if not fixed:
        N += 4 * L * e**2 * (D * s) ** 2
        N += D * s * e * (trans + B(".71") * trace) + B("1.5") * (D * s * e) ** 2
    I = (high + 2 * s) * L * s.exp() - high
    return squares, N / (1 - I) ** 2


def test_profiles(pmax, peak, stationary=False):
    # Use the unweighted principal Fourier symbol before restoring the
    # lower weights. The independent b,d strain squares remain separate.
    a, b, c = tw[0], h[0], wm[0]
    # On the even-even subspace the rms amplitudes cost at most 1/2.
    r = B(".51") if stationary else B("1.001")  # covers wall trace too
    strain = norm(
        [r * B(".71") * B("1.10") * (a + b), 2 * B("1.42") * gs[0], 3 * c, B(".36") * (a + b)]
    )
    other = norm(
        [r*b, r*(T[0] + 2 * fit[0] * P[0]), r*(a + c) + 2 * lift[0] * c * (Dmax[0] + a), r*(pm[0] + c) / low]
    )
    base = 1 - eps
    assert base > other
    theta = B(".085") if stationary else B(".11")
    x = base**2 - (1 / theta - 1) * strain**2
    y = (1 - theta) * (base - other) ** 2
    sigma2 = min(x, y) / high**2
    ss, _ = majorant(t, *vals, peak, fixed=True)
    n0 = sum(x[0] ** 2 for x in ss) / 4
    n1 = sum(x[0] * x[1] for x in ss) / 2
    # S0 is either zero or peak-bounded (wrapped flux and wall).
    # For its integrated S2 pairing use L2 times L2, also for curls.
    # Every undifferentiated leg costs at most r in L2.
    v=list(vals)
    v[7]=v[7]/r # leave derivative legs unchanged
    ss2,_=majorant(r*t,*v,1,fixed=True)
    cost = sum(x[0] * x[2] for x in ss2)
    chi = sigma2 / 2 - eps**2 - cost - 4 * n1 * B(".01") - 20 * n0
    warp = 3 * base**2 - 8 * n0 - 16 * n0 * B(".01") - 6 * n0 * B(".01") ** 2
    big = B(".015")
    assert 2 * big < low and (high + 2 * big) * (1 + 2 * big) * big.exp() - high < 1
    assert pmax < big / 3
    _, N = majorant(big, *vals, peak)
    drift = 6 * N * pmax / big**3
    show(
        "strain error, other error, linear square floor, curvature cost",
        [strain, other, sigma2 / 2, cost],
    )
    show("profile and reversed warp at zero, drift", [chi, warp, drift])
    return B(".995") * (chi - drift), B(".995") * (warp - drift)
