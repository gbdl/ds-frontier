"""Reproduce the first row of Table 3 from the matched fields of section 3.

Run python3 check_classical_remainder.py (Python 3, NumPy, SciPy).
Energies are before the common Weyl rescaling, which cancels in E/D(phi).
We bound the change of the two-derivative energy at chi=p=0, at fixed
flux and with the radius-16 exterior prescription. The mean of K_* is
one, so the Einstein normalization is the same as in the mean geometry.
See Methods.md for the bulk and wall square identities.
"""

from math import isfinite, pi, sqrt
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_finite_well as well
import check_minimum as model
import check_warp_overlap as warp
from check_flux_square import profile_bounds


def casimir_lower_bound(windings, lengths_max, shear_max):
    """Lower bound D(phi) using the retained positive windings.

    Upper bound each squared length over the whole cylinder, including
    the fibre shear. Its inverse eleventh power is then a lower bound.
    Dropping all further positive terms preserves the inequality.
    """
    U, V, F, W, Z = lengths_max[2:]
    u, v, t_shifted, s, z = windings  # t_shifted = j_t - 5 j_s/6
    fibre_max = F * abs(t_shifted) + shear_max * W * abs(s)
    length_squared_max = (
        (U * u) ** 2 + (V * v) ** 2 + (W * s) ** 2 + (Z * z) ** 2 + fibre_max**2
    )
    return 16 * model.CAS * np.sum(length_squared_max ** (-5.5))


def wall_remainder(profile, z_max):
    """Return bounds for the two relative corrections to the mean wall energy.

    On the wall write H = <K_*> at fixed x and M = <K_*> over the
    whole wall. These are K_{wall,x} and Kbar_wall in Sec. 3.1.
    The fit F_* = F_0 H/M gives E_wall/E_wall,0 = <H^2/K_*>/M^2.
    Since <H-K_*> = 0, this equals 1/M + <(H-K_*)^2/K_*>/M^2.
    """
    # Only pure z modes of h contribute to M-1. The correction delta K
    # has zero mean in x. For a normalized nonnegative source the
    # Poisson coefficients are bounded by c/p_z^2. The half-period
    # source grid has p_z = 4 pi n/Z, so sum_{n != 0} 1/p_z^2 = Z^2/48.
    inverse_momentum_sum = z_max**2 / 48
    mean_shift = profile.source_density * inverse_momentum_sum
    mean_min = 1 - mean_shift
    if mean_min <= 0 or profile.k_min <= 0:
        raise ValueError("The wall square requires positive K and wall mean.")

    # K-H retains only modes varying in y,u,v. The z-average of those
    # modes has rms <= ||h-h_x||. For the z-dependent part, evaluating
    # the Fourier series at the wall can add modes coherently. At each
    # tangential momentum apply Cauchy-Schwarz with weights 1/p_z,
    # then Parseval along the wall. This bounds its rms by
    # sqrt(sum 1/p_z^2) ||d_z h||. The pure-x delta K cancels from K-H.
    wall_mismatch = profile.non_x_rms + sqrt(inverse_momentum_sum) * profile.grad_h_rms
    normalization = mean_shift / mean_min  # |1/M - 1|
    square = wall_mismatch**2 / (profile.k_min * mean_min**2)
    return normalization, square


def run():
    # Use exactly the cylinder of the 405 ppm test, including its
    # reference Hessian axes. The physical flux enters the profile bounds.
    if (
        warp.SOFT_RANGE != well.C_ENDS
        or warp.HARD_RADIUS != well.T_RADIUS
        or not np.array_equal(warp.L0, model.L_REF)
        or not np.array_equal(warp.D0, well.SHEARS)
    ):
        raise ValueError("Profile and finite-well checks use different trial regions.")
    winds = model.images(1900 / 0.998)
    origin, axes, _ = well.reference_basis(winds)
    profile = profile_bounds(axes)
    offsets = np.array([warp.offsets(axes, direction) for direction in np.eye(10)])
    lengths_min = model.L_REF * np.exp(offsets[:7, 0])
    lengths_max = model.L_REF * np.exp(offsets[:7, 1])
    shear_max = max(abs(origin[9] + offsets[9]))
    d_min = casimir_lower_bound(winds, lengths_max, shear_max)
    if not (isfinite(d_min) and d_min > 0 and profile.k_min > 0):
        raise ValueError("Positive lower bounds on D(phi) and K_* are required.")

    # Bulk: the Y_4 + *dK_* square vanishes. P_* = (1+f)P_0 in
    # the adjusted coframe, and e = P_* - K_* P_0. Bound <|e|^2/(4K_*)>.
    X, Y, U, _, _, _, Z = lengths_min
    p0_max = profile.mean_flux_over_gap * (2 * pi / X)
    bulk = (p0_max * profile.mismatch) ** 2 / (4 * profile.k_min)

    # Wall: |b| <= 0.35. Both magnetic components are horizontal,
    # even in the adjusted fibre frame. Bound the homogeneous prefactor
    # using the minimum lengths and the largest |b| on the interval.
    wall_max = (
        2
        * model.Q
        / Z
        * (1 / (3 * (X * U) ** 2) + (4 * warp.WILSON_MAX / (X * Y)) ** 2)
    )
    normalization, square = wall_remainder(profile, lengths_max[6])
    wall = wall_max * (normalization + square)

    ppm = 1e6 / d_min
    total = ppm * (bulk + wall)
    print(
        f"Trial cylinder {well.C_ENDS}, transverse radius {well.T_RADIUS}, "
        f"|b| <= {warp.WILSON_MAX}"
    )
    print(f"Lower bound on local D(phi): {d_min:.9g} (Planck units)")
    print(f"Bulk absolute remainder bound: {ppm * bulk:.9g} ppm")
    print(f"Wall mean normalization:       {ppm * wall_max * normalization:.9g} ppm")
    print(f"Wall residual square:          {ppm * wall_max * square:.9g} ppm")
    print(f"Wall absolute remainder bound: {ppm * wall:.9g} ppm")
    print(f"Sum of absolute bounds:        {total:.9g} ppm of local D(phi)")
    if not (isfinite(total) and 0 <= total < 0.30):
        raise SystemExit(
            "FAIL: combined estimate does not establish the Table 3 bound."
        )
    print("PASS: below 0.30 ppm throughout the trial region.")


if __name__ == "__main__":
    run()
