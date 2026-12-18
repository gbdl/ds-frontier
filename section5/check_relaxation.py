"""Two-sided constrained energy comparison, Appendix C and Table 3.

Run without arguments for the rounded table. --unrounded-wall keeps the
higher-loop wall slopes .491 and .163. Both use the original averaged
couplings and the .200 one-loop slope. Increasing --motion-loss changes
only the classical bulk stiffness. This optional sensitivity test holds
all other estimates fixed and is NOT a new estimate of those inputs.
"""

from math import ceil, hypot, isfinite
from pathlib import Path
import sys, argparse
from types import SimpleNamespace
from typing import NamedTuple

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_extra_modes import (
    TABLE_ALLOWANCE_PPM, SHORT_FLOOR, JOINT, energy_check, original_floors,
    joint_floor, stress_check,
)
from force_and_stiffness_inputs import TOTAL, ROWS, CROSS
from check_stiffness import BULK, WARP, WALL, MIX, MOTION
from check_finite_well import WELL_PPM


class ShortDrive(NamedTuple):
    slope: float
    bulk_pair: tuple[float, float]
    wall_pair: tuple[float, float]
    short_pair: tuple[float, float]
    stiffness: float

    def numerator(self):
        (b, x), (w, y), (m, z) = self.bulk_pair, self.wall_pair, self.short_pair
        return self.slope / 2 + b*x + w*y + m*z

    def bound(self, gain):
        return gain * self.numerator() / self.stiffness

    def operands(self):
        return (self.slope, *self.bulk_pair, *self.wall_pair, *self.short_pair, self.stiffness)


def run(loss, estimates=TOTAL):
    if not isfinite(loss) or loss < 0:
        raise ValueError("Choose a finite, nonnegative loss.")
    # Sizes in gradient units. 'Bulk' in a force includes the independent warp.
    long_bulk, long_wall = 6.70, 1.60
    short_bulk, short_wall = 7.0, 0.85
    # Separate EFT hypothesis on the inverse pairings for the short
    # energy and long Hessian along their respective comparisons.
    # No full short response norm is inferred from these pairings.
    inverse = 1.80 / 0.83
    init_bulk, init_wall = 0.20, 0.07
    Jshort = init_bulk + estimates.short_bulk_force
    Ashort = init_wall + estimates.short_wall_force
    print(f"Long and short wall slope sums {estimates.long_wall_force:.3f}, "
          f"{estimates.short_wall_force:.3f} before the classical drive.")
    # Short-wave drive at any long displacement: use averaged long-short
    # couplings at zero short displacement, then account for omitted interactions.
    gain = 1.34
    bulk_drive = ShortDrive(Jshort, (0.174, long_bulk), (0.028, long_wall),
                            (MIX, short_wall), 0.90)
    wall_drive = ShortDrive(Ashort, (0.0035, long_bulk), (0.037, long_wall),
                            (MIX, short_bulk), 0.845)
    u, a = bulk_drive.bound(gain), wall_drive.bound(gain)
    print(f"Short displacement bounds: {u:.5f} < {short_bulk}; {a:.5f} < {short_wall}")
    assert u < short_bulk and a < short_wall
    short_energy = inverse * (Jshort**2 + Ashort**2) / 4
    print(f"Short relaxation {short_energy:.6f} ppm before rounding.")

    # Positive curvature in physical directions, negative in the constraint.
    physical = BULK + MOTION - loss - estimates.bulk_cost
    warp = WARP - estimates.bulk_cost
    wall = WALL - estimates.wall_cost
    mixing = MIX + estimates.mixing_cost
    assert min(physical, warp, wall) > 0
    bb, aa, ba = CROSS
    first = (0.120 + bb, 0.0044 + ba)
    second = (0.0153 + ba, 0.059 + aa)
    bnorm, anorm = hypot(*first), hypot(*second)
    B = physical - inverse * bnorm**2
    A = wall - inverse * anorm**2
    cross = mixing + inverse * bnorm * anorm
    lower = (B + A - hypot(B - A, 2 * cross)) / 2
    print(
        f"After allowing short waves to respond: {B:.6f} s^2 + {A:.6f} r^2 - 2({cross:.6f}) sr."
    )
    print(f"Least long-wave stiffness >= {lower:.6f}")
    assert lower > 0 and warp - inverse * bnorm**2 > 0
    # Wall correction slopes are bounded over the displacement range.
    # Only the classical cross couplings need to be added to those slopes.
    JB = (
        init_bulk
        + estimates.long_bulk_force
        + 2 * (first[0] * short_bulk + first[1] * short_wall)
    )
    JA = (
        init_wall
        + estimates.long_wall_force
        + 2 * (MIX * long_bulk + 0.0153 * short_bulk + 0.059 * short_wall)
    )
    u = (JB / 2 + mixing * long_wall) / min(physical, warp)
    a = JA / (2 * WALL)
    print(f"Long force bounds {JB:.6f}, {JA:.6f}")
    print(f"Long displacement bounds: {u:.5f} < {long_bulk}; {a:.5f} < {long_wall}")
    assert u < long_bulk and a < long_wall
    # Compare to p=0 below and to chi=0 above. Do not add both excursions.
    fall = JB**2 / (4 * physical) + JA**2 / (4 * WALL)
    rise = JB**2 / (4 * warp)
    long_energy = ceil(max(fall, rise))
    print(
        f"Long-wave change between {-fall:.5f} and {rise:.5f} ppm. Use {long_energy}."
    )
    ir = ROWS["Long-wavelength loops"].value_ppm
    matched = 0.30 + estimates.value_ppm - ir
    short_cap = ceil(100 * short_energy) / 100
    extra = TABLE_ALLOWANCE_PPM
    assert energy_check() < extra
    original = min(original_floors(physical, warp, wall, mixing, [first, second]))
    if loss == MOTION:
        assert joint_floor(original) > JOINT
    else:
        print("Sensitivity test with short floors, added sector, forces and L,B,H held fixed.")
        stress_check(original)
    total = ceil(matched + short_cap + long_energy + ir + extra)
    print("Matched + short + long + low 4d loops + extra modes")
    print(
        f"{matched:.2f} + {short_cap:.2f} + {long_energy} + {ir} + {extra} <= {total} ppm"
    )
    print(f"Margin relative to the homogeneous test: {WELL_PPM - total} ppm.")
    assert total < WELL_PPM
    # Alternative independent of the restricted inverse pairings.
    # Compare the short saddle to its pure physical and pure warp slices
    # at zero long displacement. The larger excursion suffices.
    uniform_energy = (Jshort**2 + Ashort**2) / (4 * SHORT_FLOOR)
    uniform_cap = max(32.54, ceil(100 * uniform_energy) / 100)
    uniform_sum = matched + uniform_cap + long_energy + ir + extra
    print(f"Alternative using only the uniform short floor for short energy: "
          f"{uniform_energy:.6f} ppm, use {uniform_cap:.2f}.")
    print(f"Alternative sum {uniform_sum:.2f} ppm, rounded up to {ceil(uniform_sum)} ppm.")
    if loss == MOTION:
        assert lower > 0.47 and total == 279 and short_energy < 19.76
        assert uniform_energy < 32.54 and uniform_sum < 292 < WELL_PPM

    return SimpleNamespace(
        long_bulk=long_bulk, long_wall=long_wall, short_bulk=short_bulk,
        short_wall=short_wall, gain=gain, bulk_drive=bulk_drive, wall_drive=wall_drive,
        init_bulk=init_bulk, init_wall=init_wall, inverse=inverse, physical=physical,
        B=B, A=A, cross=cross, mixing=mixing, u=u, a=a, matched=matched, ir=ir,
        short_cap=short_cap, long_energy=long_energy, extra=extra, total=total,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--motion-loss", type=float, default=MOTION)
    parser.add_argument(
        "--unrounded-wall",
        action="store_true",
        help="Keep the two slightly larger higher-loop wall slope estimates.",
    )
    args = parser.parse_args()
    estimates = TOTAL
    if args.unrounded_wall:
        estimates = TOTAL._replace(
            long_wall_force=TOTAL.long_wall_force + 0.001,
            short_wall_force=TOTAL.short_wall_force + 0.003,
        )
    run(args.motion_loss, estimates)
