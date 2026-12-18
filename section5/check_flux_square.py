"""Energy, force and stiffness of the section 3 flux–curvature square at fixed K.

Run python3 check_flux_square.py with NumPy and check_warp_overlap.py
in the same directory. The output gives bounds over the mean-field region.

Use the radius-16 exterior matching and the reference-coframe square, with
all mean fields and P0 fixed. Norms are volume-normalized L2 norms. The fit
keeps all pure-x harmonics below proper momentum 0.10 (a smooth taper may
discard any fraction of the harmonics above it). The remaining variations
of the weights/metric/warp, and all other energy terms, are treated in Appendix C.
"""

from math import exp, floor, hypot, pi, sqrt
from pathlib import Path
import sys
from typing import NamedTuple

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_warp_overlap as warp


class ProfileBounds(NamedTuple):
    non_x_rms: float
    x_tail_rms: float
    delta_k_rms: float
    k_min: float
    k_max: float
    mismatch: float
    source_density: float
    grad_h_rms: float
    mean_flux_over_gap: float


def profile_bounds(axes):
    """Uniform bounds for the matched fields on the specified mean-field cylinder."""
    lengths, c, ratio, hx_peak, a, residual_flux = warp.geometry_bounds(axes)
    short, other, oscillation = warp.warp_range(lengths, c, hx_peak)

    # <|grad h|^2> = -c <h (rho-1)> <= c osc(h), since rho has mean 1.
    # Off the pure-x row, the source harmonic carries >= 4 pi / L_perp.
    transverse_gap = 4 * pi / max(lengths[1:])
    grad_h_rms = sqrt(c * oscillation)
    non_x_rms = grad_h_rms / transverse_gap

    # On the source lattice p_n=4 pi n/X, and |h_n| <= c / p_n^2.
    # Positive unit-normalized core smoothing cannot enlarge a coefficient.
    # Sum the squares of both signs beyond the retained range, bounding
    # sum_{n>N} n^-4 by the integral from N to infinity.
    x_lower_log = (
        min(edge * axes[0, 0] for edge in warp.SOFT_RANGE)
        - warp.HARD_RADIUS * sum(axes[0, 1:] ** 2) ** 0.5
    )
    x_lower = warp.L0[0] * exp(x_lower_log)
    kept = floor(0.10 * x_lower / (4 * pi))
    x_tail_rms = (ratio / 4) * sqrt(2 / (3 * kept**3))

    # Bianchi equation for the correction to K, as in check_warp_overlap.
    # Each retained harmonic has (k/p_n)^2 <= 1/4, where k=2 pi/X.
    # Pure-x point-source Bernoulli profile: rms = peak / sqrt(5).
    multiplier = hypot(a, a + residual_flux) * residual_flux / 4
    delta_k_rms = multiplier * hx_peak / sqrt(5)
    delta_k_peak = multiplier * hx_peak
    k_min = 1 - short - other - hx_peak - delta_k_peak
    k_max = 1 + c * warp.HEAT_SPLIT + other + hx_peak / 2 + delta_k_peak

    # P_* = (1 + fitted h_x) P0 and K_* = 1 + h + delta K.
    # The first two omitted pieces have disjoint Fourier support.
    mismatch = hypot(non_x_rms, x_tail_rms) + delta_k_rms
    return ProfileBounds(
        non_x_rms,
        x_tail_rms,
        delta_k_rms,
        k_min,
        k_max,
        mismatch,
        c,
        grad_h_rms,
        residual_flux,
    )


def run():
    profile = profile_bounds(warp.neighborhood_axes(warp.winding_list()))
    mismatch, k_min, k_max = profile.mismatch, profile.k_min, profile.k_max
    # <|e|^2/(4K_*)> divided by |P0|^2/4, with e = P_* - K_* P0.
    energy_ratio = mismatch**2 / k_min
    # In units |P0|^2, test P_* + s eta with rms(eta)=|P0|.
    # E(s)-E(0) = s <e.eta/(2K)> + s^2 <|eta|^2/(4K)>.
    force = mismatch / (2 * k_min)
    quadratic = 1 / (4 * k_max)
    print(
        f"RMS bounds: non-x h {profile.non_x_rms:.9g}, omitted x harmonics {profile.x_tail_rms:.9g}, "
        f"Bianchi correction {profile.delta_k_rms:.9g}"
    )
    print(f"{k_min:.7f} <= K_* <= {k_max:.7f}")
    print(f"RMS(P_* - K_* P0) / |P0| <= {mismatch:.9g}")
    print(f"Residual square / mean square energy <= {energy_ratio:.9g}")
    print(
        f"In units |P0|^2: |linear coefficient| <= {force:.9g}; "
        f"quadratic coefficient >= {quadratic:.9g}"
    )
    assert k_min > 0.987 and k_max < 1.005 and mismatch < 3.93e-5
    assert energy_ratio < (3.93e-5) ** 2 / 0.987 < 1.57e-9


if __name__ == "__main__":
    run()
