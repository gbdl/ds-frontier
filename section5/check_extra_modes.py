"""Restore additional modes at fixed mean fields. See Additional-modes.md.
Run directly for supporting calculations, matrix construction and energy.
All stiffness coefficients multiply a squared norm (half the Hessian).
"""

from fractions import Fraction as F
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import extra_mode_inputs as inputs
from check_stiffness import BULK, WARP, WALL, MIX
from force_and_stiffness_inputs import TOTAL, CROSS

TABLE_ALLOWANCE_PPM = 1.50
# EFT estimates, in millionths of sqrt(D), on the FULL short + long force.
FORCE = np.array([0.23, 0.71])
MOTION_RANGE = 14.0


def symmetric(a, b, c):
    return np.array([[a, b], [b, c]])


# Uniform half-Hessian estimates on arbitrary resolved short vectors, of
# either sign before the additional L,B,H losses. These are independent
# of the 1.80/.83 estimate on inverse pairings and the 1.34 driven cap.
SHORT_FLOOR = 0.28
ORIGINAL, ADDED, JOINT = 0.110, 0.115, 0.030
CAP = symmetric(0.034, 0.037, 0.053)


def least(matrix):
    return np.linalg.eigvalsh(matrix)[0]


def signed_floors(fixed, coupling, short, warp, warp_cross):
    """Bulk and wall in each physical band. Warp has no wall coordinates.
    After reversing warp rows the opposite-sign terms cancel in the
    symmetric part. Both comparisons use the same direct-sum norm.
    """
    physical = np.block([[fixed, -coupling], [-coupling.T, short]])
    negative = symmetric(warp, -warp_cross, short[0, 0])
    return least(physical), least(negative)


def original_floors(physical, warp, wall, mixing, coupling, short=SHORT_FLOOR):
    coupling = np.asarray(coupling)
    return signed_floors(symmetric(physical, -mixing, wall), coupling,
                         short * np.eye(2), warp, coupling[0, 0])


def sector_checks(verbose):
    bb, aa, ba = CROSS
    old = original_floors(BULK-TOTAL.bulk_cost, WARP-TOTAL.bulk_cost,
                          WALL-TOTAL.wall_cost, MIX+TOTAL.mixing_cost,
                          [[.120+bb, .0044+ba], [.0153+ba, .059+aa]])
    assert min(old) > ORIGINAL
    classical = symmetric(0.870, -0.010, 0.915)
    interaction = symmetric(0.129, 0.080, 0.107)
    core = symmetric(0.088, 0.021, 0.007)
    fixed = classical - interaction - core
    coupling = symmetric(0.160, 0.010, 0.086) + symmetric(0.188, 0.088, 0.084)
    short = np.diag([0.765 / 1.82, 0.890 / 1.64])
    np.testing.assert_allclose(fixed, symmetric(0.653, -0.111, 0.801))
    np.testing.assert_allclose(coupling, symmetric(0.348, 0.098, 0.170))
    # Illustrative losses only. The actual uniform floors are hypotheses.
    short_example = symmetric(0.765 - 0.22, -0.12, 0.890 - 0.15)
    assert least(short_example - short) > .0356
    # Include direct flux overlap in the reference norm. See check_frame_bounds.py.
    assert np.linalg.norm(symmetric(0.131, 0.041, 0.080), 2) < 0.160
    new = signed_floors(fixed, coupling, short, 1.31-.129-.088, .180+.188)
    assert min(new) > ADDED
    if verbose:
        print("1. Added sector and original sector, including both bands.")
        print(f"Original physical {old[0]:.8f}, reversed warp {old[1]:.8f}. Use .110.")
        print(f"Added physical {new[0]:.8f}, reversed warp {new[1]:.8f}. Use .115.")
    return min(old), min(new)


def joint_matrix(original):
    """Recompute the conservative comparison when the original inputs vary.
    Keep the added uniform floor and pairwise adverse losses fixed.
    """
    return np.diag([min(original, ORIGINAL), ADDED]) - CAP


def joint_floor(original):
    return least(joint_matrix(original))


def added_force_speed(original):
    """Sharper sensitivity test for a constant force on added modes only.

    For sector speeds v=(v_O,v_A), 2 v^T Q v <= |F| v_A and
    v_A^2 <= (Q^-1)_AA v^T Q v. The same argument for a displacement
    at parameter t uses t|F|, by integrating the Hessian on the segment.
    """
    Q = joint_matrix(original)
    q = least(Q)
    if q <= 0:
        return np.inf
    return np.linalg.norm(FORCE) * np.sqrt(np.linalg.inv(Q)[1, 1] / q) / 2


def stress_check(original):
    q = joint_floor(original)
    speed = added_force_speed(original)
    assert q > 0 and speed < MOTION_RANGE
    assert .5 * np.linalg.norm(FORCE) * speed * 1e-6 < TABLE_ALLOWANCE_PPM
    print(f"Full original {original:.8f}, joint {q:.8f}, "
          f"motion using added force {speed:.6f} < {MOTION_RANGE:g}")


def check_rounded_floors():
    """Exact Schur checks of the two stated decimal comparison matrices."""
    def check(long, cross, short, warp, floor):
        p, m, a = map(F, long)
        b, c, d, e = map(F, cross)
        r, h = map(F, warp)
        u, v = (x - floor for x in short)
        assert u > 0 and v > 0
        # Physical comparison minus floor times identity.
        x = p - floor - b*b/u - c*c/v
        y = a - floor - d*d/u - e*e/v
        z = m + b*d/u + c*e/v
        assert x > 0 and x*y > z*z
        # Reversed warp comparison minus the same floor.
        assert (r - floor)*u > h*h

    check((".803", ".084", ".753"), (".290", ".0754", ".0863", ".116"),
          (F(".28"), F(".28")), ("1.351", ".290"), F(".110"))
    check((".653", ".111", ".801"), (".348", ".098", ".098", ".170"),
          (F(".765")/F("1.82"), F(".890")/F("1.64")), ("1.093", ".368"), F(".115"))


def mix(original, added, verbose):
    """Indices original, added. Each adverse pair acts on two band sizes."""
    L = symmetric(0.015, 0.0175, 0.022)
    B = symmetric(0.015, 0.0175, 0.021)
    H = symmetric(0.022, 0.020, 0.038)
    loss = np.empty_like(CAP)
    for ij in np.ndindex(CAP.shape):
        # Exact norm cap. Positive trace makes the top eigenvalue dominant.
        l, b, h, cap = [F(str(x[ij])) for x in (L, B, H, CAP)]
        assert l + h > 0 and cap > l and (cap-l)*(cap-h) > b*b
        loss[ij] = np.linalg.norm(symmetric(L[ij], B[ij], H[ij]), 2)
    # Entrywise rounding is adverse on nonnegative sector sizes.
    assert np.all(loss < CAP)
    unrounded = least(np.diag([original, added]) - loss)
    assert unrounded > .03358 and joint_floor(original) > JOINT
    # Exact determinant test after reserving .030 on each sector.
    assert F(".046") * F(".032") > F(".037")**2
    if verbose:
        print("2. Losses on pairs of full sector sizes, including both bands.")
        print(loss)
        print("Rounded comparison")
        print(np.diag([ORIGINAL, ADDED]) - CAP)
        print(f"Joint coefficient {unrounded:.8f} before rounding. Use {JOINT:.3f}.")


def continuation(cost, verbose):
    """Subtract and restore the linear force at the original stationary point."""
    force = np.linalg.norm(FORCE)
    radial = 2 * cost * MOTION_RANGE
    assert radial > force
    speed = force / (2 * cost)
    assert speed < MOTION_RANGE
    if cost == JOINT:
        f2 = F(".23")**2 + F(".71")**2
        assert f2 < F(".747")**2 < F(".840")**2
        assert f2 < (2 * F(".030") * F("12.44"))**2
        assert force < .747 < radial and speed < 12.44
    # The distance at parameter t is bounded by t times the speed.
    # Force times displacement has units 10^-12 D = 10^-6 ppm.
    ppm = 0.5 * force * speed * 1e-6
    assert ppm < 0.001 < TABLE_ALLOWANCE_PPM
    if verbose:
        print("3. Force and motion in millionths of sqrt(D).")
        print(f"Radial restoring term {radial:.6f} exceeds force norm {force:.6f}.")
        print(f"Joint speed <= {speed:.6f} < {MOTION_RANGE:g}, including short waves.")
        print(f"Absolute neutral relaxation <= {ppm:.8g} ppm.")
        print(f"Retain {TABLE_ALLOWANCE_PPM:.2f} ppm in Table 3.")
        print(f"Scaling both force caps alone by {MOTION_RANGE / speed:.4f} exhausts this motion test.")
    return ppm


def energy_check(verbose=False):
    check_rounded_floors()
    original, added = sector_checks(verbose)
    mix(original, added, verbose)
    return continuation(JOINT, verbose)


def run():
    print(
        "Supporting calculations. EFT and multiplier inputs are listed in Additional-modes.md."
    )
    inputs.run()
    energy_check(verbose=True)
    # Kinetic normalization: T=1 and y=sqrt(T_L/T). From the trace
    # inequality, |d|/sqrt(2T) <= sqrt(7/25) y + (27/25)*.12.
    # Check .45 T_L+.09 T_H-d^2/2 >=0 at the minimum of this parabola.
    a, b = np.sqrt(7 / 25), 27 / 25 * 0.12
    y = np.clip(a * b / (0.36 - a * a), 0, 1)
    assert 0.09 + 0.36 * y * y - (a * y + b) ** 2 > 0
    # Assume these bounds on the order-reduced projected velocities with
    # boundary terms included. Reserve .14 for short projection uncertainty.
    K = symmetric(.55 - .16, -.31, .91 - .43 - .14)
    kinetic = K[0, 0] - K[0, 1]**2 / K[1, 1]
    print(f"Long-wave kinetic Schur coefficient {kinetic:.8f}, joint coefficient {least(K):.8f}")
    assert kinetic > .107 and least(K) > .05399
    print("Inputs are EFT estimates. No determination of the heavy spectrum.")


if __name__ == "__main__":
    run()
