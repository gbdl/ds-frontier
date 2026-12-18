"""Classical tadpoles at the matched fields, Appendix C, in ppm per unit step.

Run python3 check_classical_forces.py (NumPy). The profile calculation is
uniform on the mean-field cylinder at matching radius 16. The second half
contracts these profiles with analytic estimates for allowed test fields
listed in Methods.md. No modes are fitted
to maximize a force. No loop or unknown core operator enters here.
"""

from math import exp, hypot, isfinite, pi, sinh, sqrt
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_flux_square import profile_bounds
import check_warp_overlap as warp


def check(name, value, cap):
    print(f"  {name:<45} {value:.8g}  <= {cap:g}")
    if not (isfinite(value) and 0 <= value <= cap):
        raise ValueError(f"{name} exceeds the input used downstream")
    return cap


def wall_non_x(lengths, z_min, c):
    """RMS of K_wall minus its wall average at fixed x.

    The point-source Poisson coefficient on the wall at tangential
    momentum p is bounded by c/p^2 * xi/sinh(xi), xi=p Z/4. Spherical
    regulation off the wall changes only a constant. The Bianchi
    correction depends only on x. Sum squared coefficients by Parseval.
    For an even decreasing summand use peak + integral/pitch for a
    lattice sum (also bounds the shifted sums from the shears).
    """
    X, Y, U, V, _ = lengths
    dx, dy, du = 4 * pi / X, 4 * pi / Y, 4 * pi / max(U, V)
    # u=v momentum zero, y momentum nonzero. Drop the damping factor,
    # sum over x and use zeta(4)=pi^4/90 and zeta(3)<1.203.
    y = 2 * (pi**4 / (90 * dy**4) + pi * 1.203 / (2 * dx * dy**3))
    # Shell max(|n_u|,|n_v|)=n has 8n members, p>=n*du.
    # Sum p^-4 over x,y by peak + two line integrals + plane integral.
    # This sum falls at least as n^-2. Relative squared damping is
    # <= n^2 exp(-2(n-1)xi), so sum n exp(-2(n-1)xi) to infinity.
    xi = du * z_min / 4
    plane = 1 / du**4 + pi * (1 / dx + 1 / dy) / (2 * du**3) + pi / (dx * dy * du**2)
    uv = 8 * plane * (xi / sinh(xi)) ** 2 / (1 - exp(-2 * xi)) ** 2
    return c * sqrt(y + uv)


def run():
    print("1. Uniform Poisson and frame bounds at matching radius 16")
    axes = warp.neighborhood_axes(warp.winding_list())
    L, c, _, hx, _, _ = warp.geometry_bounds(axes)
    z_min = warp.L0[6] * exp(warp.offsets(axes, np.eye(10)[6])[0])
    prof = profile_bounds(axes)
    short, other, _ = warp.warp_range(L, c, hx)
    # <h>=0 and rho>=0 of mean 1 give ||grad h||^2 <= c*(-min h).
    # Relative to check_flux_square.py replace osc(h) by -min h.
    grad_h = sqrt(c * (short + other + hx))
    non_x = grad_h * max(L[1:]) / (4 * pi)
    err = check(
        "RMS(e) / |P0|", hypot(non_x, prof.x_tail_rms) + prof.delta_k_rms, 3.4e-5
    )
    floor = 0.987
    if prof.k_min <= floor:
        raise ValueError("K floor violated")
    peak = check("max |e| / |P0|", hx + max(1 - prof.k_min, prof.k_max - 1), 0.022)
    fit = check("RMS of pure-x fit", hx / sqrt(5), 0.00376)
    k_rms = check("RMS(K-1)", hypot(hx / sqrt(5), non_x) + prof.delta_k_rms, 0.00376)
    # The coframe change integrates the fit. Each mode has pitch >= 2k.
    tilt = check("max coframe change", hx * prof.mean_flux_over_gap / 2, 1.08e-5)
    wall_err = check("RMS(K_wall - K_wall,x)", wall_non_x(L, z_min, c), 3.31e-6)
    mean_err = check("|mean K_wall - 1|", c * L[4] ** 2 / 48, 2e-10)

    # The ratios and gradient estimate are tested by check_geometry.py and
    # check_stiffness.py. Wall trace and pressure estimates are inputs here.
    # One unit has gradient norm s0=0.001 sqrt(D), energy unit s0^2.
    print("2. Analytic inputs and contractions (ppm per unit displacement)")
    P, W, gap = 1.763, 0.395, sqrt(2.39e-6)  # |P0|/sqrt(D), wall energy/D, sqrt(D)/k
    pk = check("|P0|/k", prof.mean_flux_over_gap, 0.0026)
    dK, metric = 2.04, sqrt(2)  # ||grad dot K||/s0, ||grad dot b_metric||/s0
    rep = 1.47  # metric action on the form indices
    fluct, trace, mean_trace = 0.0046, 1.002, 0.00030  # pressure variation, wall traces
    print(f"  |P0|/sqrt(D) <= {P}, wall energy/D <= {W}, sqrt(D)/k <= {gap:.7g}")
    print(f"  gradient factors {dK}, sqrt(2), form factor {rep}")
    print(
        f"  relative pressure RMS {fluct}, wall trace {trace}, mean trace {mean_trace}"
    )
    # dot e = dot P - P0 dot K has rms <= 2 s0. For <e^2 dot K>
    # use one peak e, one rms e, and ||dot K|| <= dK*s0/k.
    mismatch = 1000 * P * (err / floor + peak * err * pk * dK / (4 * floor**2))
    # Mean dot P from coframe conversion and action of metric on fitted flux.
    frame = 500 * P * (sqrt(2) * tilt * 2 + rep * metric * fit * pk)
    b1 = check("bulk: mismatch terms", mismatch, 0.066)
    b2 = check("bulk: change of frame", frame, 0.050)

    # A constant wall pressure probes the small wall mean of a bulk wave.
    # Its varying part pairs with the full trace. The wall metric acts on
    # the ASD magnetic square (factor 2 sqrt(2)) and on 1/K (factor dK).
    wall_overlap = mean_trace + trace * fluct
    stress = 1000 * gap * W * wall_overlap * (dK + 2 * sqrt(2) * metric)
    b3 = check("bulk: wall stress", stress, 0.020)
    # p multiplies both energy densities by (1+p)^2. Its bulk mean is zero.
    p_stress = 2000 * gap * (P**2 / 4 * fluct + W * wall_overlap)
    w1 = check("warp: bulk and wall stress", p_stress, 0.021)
    # Differentiate I^-2. Mean terms in dot I vanish. The surviving
    # overlap with K-1 is bounded by its rms and the inverse gap.
    energy = P**2 / 4 + W + 0.30e-6  # two-derivative energy/D before Casimir
    newton = 2000 * gap * energy * k_rms
    b4 = check("bulk: Einstein normalization", metric * newton, 0.021)
    w2 = check("warp: Einstein normalization", newton, 0.015)
    bulk, warp_only = b1 + b2 + b3 + b4, w1 + w2
    print(f"  Separate rounded slope bounds: bulk {bulk:.3f}, warp {warp_only:.3f}")
    check("joint bulk and warp, Euclidean norm", hypot(bulk, warp_only), 0.20)

    # Wall direction. In the homogeneous coframe the constant magnetic
    # weight drops out. Bound its residual by wall_err/Kmin. In the
    # fitted coframe the extra term comes from tilt times the mixed
    # field-strength variation. For a simple wedge |sqrt(2) Pi_- (a^b)|
    # <= |a| |b|. Use Cauchy-Schwarz over the two fibre indices.
    asd, field = 1.006, 1.105  # sqrt(2) times ASD and full derivative bounds
    lift, lift_fit = 0.00354, 0.010  # induced bulk flux / s0, residual mean projection
    print(
        f"  Wall derivative factors {asd}, {field}, lift {lift}, fit fraction {lift_fit}"
    )
    direct = (
        2000
        * sqrt(W)
        / (1 - mean_err)
        * (asd * wall_err / floor + field * tilt * prof.k_max / floor)
    )
    # Pair P*/K = P0 + e/K with induced flux. The constant projection
    # vanishes before the fit. Use the .010 bound for the fit correction.
    induced = 500 * P * lift * (lift_fit + err / floor)
    a1 = check("wall: magnetic term", direct, 0.026)
    a2 = check("wall: induced bulk flux", induced, 0.040)
    check("wall sum", a1 + a2, 0.07)
    print("PASS. Conditional on the stated analytic inputs. Radius transfer,")
    print("loop corrections and the full stiffness calculation are separate.")


if __name__ == "__main__":
    run()
