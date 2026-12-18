"""Classical quadratic cost for neutral bulk waves, Appendix C.

No Hessian eigenmodes are fitted. Each slot below is a norm for the SAME
step, divided by sqrt(D). Their squared length is C_ref/D. The coefficients
of the linearized Bianchi and frame estimates are analytic inputs.
"""

import numpy as np
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_flux_square import profile_bounds
import check_warp_overlap as warp

# Losses in the ratio (half Hessian)/(leading squares). The last is spare
# room for wall metric dependence and the four-dimensional Planck normalization.
WEIGHT, FRAME, MOTION, OTHER = 0.014, 0.0175, 0.0285, 0.004
BULK = 1 - (WEIGHT + FRAME + MOTION + OTHER)
WALL = 0.847
WARP = 1.484
MIX = 0.014


def bianchi_rows():
    """Eliminate S,J from two simultaneous inequalities.

    Input slots are [U/sqrt(2), R/2, T/2, Z/2].
    U = rms gradient of log metric blocks. R,T,Z are rms variations
    of mismatch, transverse square argument and two-leg flux.
    S = joint norm of one-leg flux and fibre-connection gradient.
    J = rms gradient of delta K. The inverse on the left is nonnegative,
    so multiplying the inequalities by it preserves their direction.
    """
    return np.linalg.solve(
        [[1, -0.00255], [-0.1473, 1]],
        [[0.3062 * np.sqrt(2), 2, 0, 0.1473 * 2], [0.078 * np.sqrt(2), 0, 2, 0]],
    )


def run(*, return_losses=False):
    axes = warp.neighborhood_axes(warp.winding_list())
    import check_norm_inputs
    check_norm_inputs.run(axes)
    f = profile_bounds(axes)
    hx = warp.geometry_bounds(axes)[3]
    peak = hx + max(1 - f.k_min, f.k_max - 1)
    pk = f.mean_flux_over_gap
    S, J = np.linalg.norm(bianchi_rows(), axis=1)
    print(
        f"Bianchi estimates per sqrt(C_ref): S <= {S:.6f}, ||grad delta K|| <= {J:.6f}"
    )
    assert S < 2.070 and J < 2.033
    # At radius 16 the weighted mismatch square has argument
    # delta e - e_* delta K/K_*. Use the gap to bound ||delta K||.
    # In the vector of square roots of costs this changes one slot
    # by at most eps. The least of 1,K,1/K,1/K^2 bounds all weights.
    eps = peak * pk * J / (2 * f.k_min)
    weight = 1 - min(1.0, f.k_min, 1 / f.k_max**2) * (1 - eps) ** 2
    # Pair the second-order coefficient of P with P_*/(2K_*).
    # Bound each slot separately by its largest possible value.
    U, Z = np.sqrt(2), 2.0
    k_times_P2 = (
        1.47 * np.sqrt(2) * U * S + 1.47**2 * U**2 * 0.0027 / 2 + np.sqrt(2) * S * Z
    )
    frame = 0.5 * pk * (1 + peak / f.k_min) * k_times_P2
    print(f"Matched weights and mismatch: loss <= {weight:.7f} (use {WEIGHT})")
    print(f"Second variation of P:         loss <= {frame:.7f} (use {FRAME})")
    assert 0 <= weight < WEIGHT and 0 <= frame < FRAME
    print(f"Through-motion estimate {MOTION}; small-term reserve {OTHER}.")
    print(
        f"Classical bulk floor {BULK:.3f}; bulk-only drop <= {0.157**2 / (4 * BULK):.6f} ppm."
    )
    # Magnetic twist mixes horizontal and fibre components of delta A.
    # Smallest squared singular value of a shear in the square argument.
    shear = np.array([[1, -0.102], [0, 1.0]])
    magnetic = np.linalg.svd(shear, compute_uv=False)[-1] ** 2 / 1.005
    second_lift = 0.5 * pk * (1 + peak / f.k_min) * 2.22
    print(
        f"Leading wall estimate {magnetic:.6f}, adverse second CS lift {second_lift:.6f}"
    )
    assert magnetic > 0.896 and 0.896 - second_lift > 0.892
    # Estimated joint bulk-wall coupling at matching + its possible change.
    mixed = np.hypot(0.0022 + 0.0075, 0.004) + np.hypot(0.00275, 0.00113)
    print(f"Mixed coupling <= {mixed:.6f} (use {MIX}).")
    assert mixed < MIX and 1.490 - 0.0041 > WARP
    assert abs(BULK - 0.936) < 1e-12 and 0.892 - 0.0441 >= WALL
    return (weight, frame) if return_losses else frame


if __name__ == "__main__":
    run()
