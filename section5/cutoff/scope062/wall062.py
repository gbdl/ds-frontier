"""Separate wall inequality at the 0.062 xy-disk stationary point.
Uses the twist-4 bundle action checked in projection.py and Projection.md.
No charged spectrum or glide matrices are inferred from the neutral Hessian.
"""

from profiles import *
from projection import test_projection


def wall_test(peak, shift):
    test_projection()
    assert peak <= 2070 and shift < B("2.3e-7")
    s = B("2.3e-7")
    assert tw[0] < B(".1") and wm[0] < B(".0018")
    # Cover the center ball. Units of magnetic field are k^2.
    stretch = (5 * radius).exp()
    bl = 4 * B.pi() / (3 * X * U * k**2)
    assert 960 < bl / stretch and bl * stretch < 965
    assert w0 / (2 * radius).exp() > B(".00157")
    # Gap checks. See Sectors.md for the representation decomposition.
    assert X / (2 * F * stretch) > 200 and X / (3 * W * stretch) > 200
    assert X / (3 * U * stretch) > 200 and X / (6 * V * stretch) > 200
    # Y=A^2 acts trivially on the exceptional colour, so its y label is integral.
    assert (X / (Y * stretch))**2 > 42 * 965
    blo, bhi = B(".979"), B("1.021")
    assert B(".98") / (1 + mean[0]) > blo and B("1.02") / (1 - mean[0]) < bhi
    assert blo * 960 > 30**2 and B(200) ** 2 > 3 * 1450
    # ||D a||_2=1. Light-sector adverse spin <= Bmax/(3 Bmin).
    # The factor 3 uses exclusion of the even lowering kernel only.
    spin = bhi / (3 * blo)
    good = bhi / blo
    comm = B(".2") / 30
    # Use the largest magnetic coupling even for the light waves.
    jmax = 1450 / B(".00157")
    dc = B(".1") / 30 + 2 * s * jmax / 30
    curlLo = (1 - spin - comm).sqrt() - dc
    curlHi = (1 + good + comm).sqrt() + dc
    assert curlLo > 0
    field = (2070 * Dmax[0] + 2 * tw[0]) * s / B(".00157")
    # Pointwise wall form differs from the identity minus the unweighted
    # horizontal Pontryagin form by operator norm <= 0.043.
    diff = 2 * (1 / B(".98") - 1) + 2 / B(".98") * ((40 * s).exp() - 1)
    assert diff < B(".043")
    # Drift of the spin and weighted norm. Stokes on the unweighted
    # Pontryagin variation costs the derivative of the fibre area form.
    bracket = (bhi + field) / blo
    # Improve the UNWEIGHTED spin drift by parts, keeping the absolute
    # pointwise bound above in the small operator error and CS lift.
    # With C = displaced V connection minus fit, ||C||_inf <= 2s.
    # 2 sum_{i<j} (Di Cj - Dj Ci) [a_i,a_j]_V integrates to
    # -2 sum_{i,j} Cj [a_i,Di a_j]_V, since sum Di a_i = 0.
    # Fitted frame derivatives have zero divergence. V is parallel.
    # Use root-plane coupling <= jmax, ||a|| <= 1/30, ||Da||=1.
    # The algebraic twist part of dC costs 2s * tw * jmax/30^2.
    # On the compact wall the invariant pairing has no boundary term.
    spin_drift = 4 * s * jmax / 30 + 2 * s * tw[0] * jmax / 30**2
    energy = (
        curlLo**2 - spin - spin_drift - B(".043") * (curlHi**2 + bracket) - B(".2") * curlHi / 30
    )
    # Bounds in peak norm on the bulk residuals at the displaced solution.
    # Double s for undifferentiated rms entries, use a pointwise symbol cap.
    local = list(vals)
    local[6] = B(100000)
    local[7] = 2070 * Dmax[0]
    squares, _ = majorant(2 * s, *local, 2070)
    pressure = norm(squares[2:5])
    transform = (20 * s).exp() / (low - 2 * s)
    assert transform < B("1.14")
    # Second-order CS transgression, in L1. Last term in the
    # pressure pairing includes the explicit warp-gradient cross term.
    dg = curlHi / 60 + lift[0] * 3 * (curlHi**2 + bracket)
    cost = B("1.14") * (2 * pressure + 4 * (2 * s).exp() * 2070 * Dmax[0] * s) * dg
    show(
        "Extra wall: curl lower, wall coefficient, bulk loss, net coefficient",
        [curlLo, energy, cost, energy - cost],
    )
    assert energy - cost > B(".04")
    print("PASS extra wall inequality including the twist-4 magnetic projection.")
