"""Origin profile forces and mixed Hessian in the localized background."""

from profiles import *


def axial():
    # Pointwise in y, expand the joint action in profiles. Bound the constant
    # term using variance, the linear term using zero means, and all higher
    # terms by one convergent positive power series.
    scale = 136000 * (12 * t).exp()  # Q/4
    ss = P * P + Wm * Wm
    err = scale * ss * Jerr
    # Slice-average of t_weight-1 and of t_weight^2-1 in L1.
    # Bulk denominator g=1+f, wall denominator g0=bar K.
    sl = (xres + J) / (1 - fit) + mi * (mean + J * Kinv)
    t1 = res * Kinv * mi + mean * mi  # rms
    t2 = 2 * sl + t1**2
    # Unit profile step. Only even cosines pair with invariant fits.
    # All such nonconstant modes have rms amplitudes <= 1/2.
    f = B(".0035") * (2 * t).exp()
    pm, h, tw, wm = data[2:6]
    # Use L2 in x for pairings with differentiated profiles. Their
    # gradient norms, unlike their peak derivatives, cost no mode count.
    # L2 bound for the slice mean of r^2 and its two mean derivatives:
    # order 0 and rr', rr'' use a slice rms bound on r. For (r')^2
    # put one derivative in the peak norm and one in the bulk/wall rms.
    cap = B(".029")
    assert K[1] + fit[1] < 11 and 2 * K[1] < 11
    rr = S([cap * res[0], 2 * cap * res[1], 2 * cap * res[2] + 11 * res[1]])
    assert all((1 / (1 - fit))[j] < Kinv[j] for j in range(3))
    sl2 = xres / (1 - fit) + mi * (mean + rr * Kinv**2)
    pp = 4 * tw + 2 * wm + 3 * (tw + h + pm)
    wp = 2 * tw + 3 * wm
    v = (B("2.5") * f * P + wf * Wm) / 2 + sl * pp + sl2
    w = (f * P + B("1.1") * wf * Wm) / 2 + sl * wp + sl2
    linear = scale * (2 * (P * v + Wm * w) + 2 * ss * t2 + ss * (1 + Jerr) * krms / 2)
    # Warp slope. g²/K = K+2r+r²/K. The K term cancels
    # the Einstein divisor in the bulk. Wall and bulk x means of K
    # differ only by off-x modes traced to the wall.
    lp = (
        scale
        * 2
        * (
            P**2 * (xres + 2 * J + Jerr * krms / 2)
            + Wm**2 * (mi**2 * (off / 2 + 2 * J) + (mi**2 - 1 + Jerr) * krms / 2)
        )
    )
    ln = linear + lp  # conservative joint norm
    show("Origin profile forces, chi and warp (joint units)", [linear[0] * u, lp[0] * u])
    show("Variance value, gradient, Hessian bounds", [err[0], err[1], 2 * err[2]])
    show("Linear coefficient and derivatives (joint units)", [u * ln[0], u * ln[1], 2 * u * ln[2]])
    return scale, err, ln


def even_force(scale, rows):
    # Bound the nonzero even n_y rows, averaged over u,v, in L2_xy.
    # The full sum over n_z includes the wall as well as the bulk.
    A = 2 * X / Y * (1 - eps)
    assert rate(1, 0, 0, 0, 0, 0, -1) < B("2.1")
    Az = 2 * X / Z * (1 - eps)
    c = 32 * q / (X * Y * U * V * Z)

    def row(a):
        return (1 / a**4 + B.pi() / (2 * a**3)).sqrt()

    row2 = (
        B(2).sqrt()
        * c
        / k**2
        * (2 * radius).exp()
        * norm([row(i * A) + 6 * row(Az) for i in range(1, rows + 1)])
    )
    show("Even transverse Fourier rows including wall", row2)
    H = row2 * jet(1, 11, 180)
    # Slice rms at fixed (x,y) controls products of residuals. Then
    # pair in L2_xy, independent of the number of retained plane waves.
    cap = B(".043")
    rr = S([cap * res[0], 2 * cap * res[1], 2 * cap * res[2] + 11 * res[1]])
    variance = rr * Kinv
    R = mi * Kinv * (H + variance)
    R2 = 2 * R + mi**2 * (rr * Kinv**2 + 2 * mean * res * Kinv + mean**2)
    amp = Y / (2 * X)
    # delta P and the normalized wall (anti-self-dual) variation.
    v = R * (Dmax + (2 * tw + wm + 3 * (tw + h)) * amp)
    w = B("1.42") * R * (Dmax + (tw + 3 * wm) * amp)
    ss = P * P + Wm * Wm
    lin = scale * (2 * (P * v + Wm * w) + ss * amp * (R2 + (1 + Jerr) * H))
    lp = 2 * scale * ss * amp * (mi**2 * (H + variance) + (1 + Jerr) * H)
    show("Even nonaxial profile and warp forces in joint units", [lin[0] * u, lp[0] * u])
    return lin + lp


def test_joint(pmax, even, peak):
    scale, err, ln = axial()
    if even:
        extra = even_force(scale, even)
        ln = S([norm([ln[i], extra[i]]) for i in range(3)])
    # Positive series bounds for all degrees >=2 in the profiles.
    big = B(".006")
    assert pmax < big / 3
    _, N = majorant(big, *data, peak)
    remainder = 4 * scale * N * (pmax / big) ** 2
    meanerr = err + ln * pmax + remainder
    cross = u * (ln[1] + 2 * remainder[1] / pmax)
    show(
        "Mean gradient perturbation, Hessian loss, mixed norm", [meanerr[1], 2 * meanerr[2], cross]
    )
    return ln, meanerr, cross
