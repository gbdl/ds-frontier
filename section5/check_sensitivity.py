"""Separate sensitivity tests for Appendix C. See Sensitivity.md.

The inequalities use exact fractions for the stated decimal inputs.
Only the printed approximations use floating point.
"""

from fractions import Fraction as F
from math import sqrt


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def check_floor(label, matrix, diagonal):
    """Test positive definiteness after subtracting the specified diagonal."""
    m = [[F(value) for value in row] for row in matrix]
    require(len(m) == len(diagonal) and m == [list(row) for row in zip(*m)],
            f"{label} needs a symmetric matrix")
    for i, floor in enumerate(diagonal):
        m[i][i] -= F(floor)
    # Each positive pivot completes one square and leaves its Schur complement.
    while m:
        pivot = m[0][0]
        require(pivot > 0, f"{label} has a nonpositive pivot")
        m = [[row[j] - row[0] * m[0][j] / pivot for j in range(1, len(m))]
             for row in m[1:]]


def packet_test():
    """Reduce both uniform short-wave bounds in Additional-modes.md §8.2."""
    factor = F(".95")
    original = factor * F(".28")
    bulk = factor * F(".765") / F("1.82")
    wall = factor * F(".890") / F("1.64")
    # Reserve distinct costs for long and short waves within each sector.
    lo, la, so, sa = map(F, (".1346", ".101", ".09133", ".10357"))
    check_floor("Original physical", [
        [".803", "-.084", "-.290", "-.0754"],
        ["-.084", ".753", "-.0863", "-.116"],
        ["-.290", "-.0863", original, 0],
        ["-.0754", "-.116", 0, original],
    ], [lo, lo, so, so])
    check_floor("Added physical", [
        [".653", "-.111", "-.348", "-.098"],
        ["-.111", ".801", "-.098", "-.170"],
        ["-.348", "-.098", bulk, 0],
        ["-.098", "-.170", 0, wall],
    ], [la, la, sa, sa])
    check_floor("Original reversed warp", [
        ["1.351", "-.290"], ["-.290", original],
    ], [lo, so])
    check_floor("Added reversed warp", [
        ["1.093", "-.368"], ["-.368", bulk],
    ], [la, sa])

    # Blocks L, B, B, H in §8.3. Each band lists original then added.
    losses = [
        [".015", ".0175", ".015", ".0175"],
        [".0175", ".022", ".0175", ".021"],
        [".015", ".0175", ".022", ".020"],
        [".0175", ".021", ".020", ".038"],
    ]
    q = [[-F(value) for value in row] for row in losses]
    for i, floor in enumerate((lo, la, so, sa)):
        q[i][i] += floor
    uniform, inverse = F(".023"), F("31.2")
    check_floor("Joint stiffness", q, [uniform] * 4)
    check_floor("Added force projection", q, [0, 1 / inverse, 0, 1 / inverse])
    force_sq = F(".23")**2 + F(".71")**2
    speed_sq = force_sq * inverse / (4 * uniform)
    require(speed_sq < F("13.744")**2 < 14**2, "Neutral motion")
    print("Short-wave floors x 0.95 | joint coefficient > 0.023 | "
          f"speed bound {sqrt(speed_sq):.6f} < 13.744 < 14")


def kinetic_test():
    """Raise the kinetic losses while holding the trace allowance fixed."""
    scale = F("1.10")
    a_sq, b = F(7, 25), F(27, 25) * F(".12")
    # For x² + y² = 1, use 2ab x <= t x² + a² b² / t.
    t = F(".1")
    common = 1 - b**2 - a_sq * b**2 / t
    long = common - a_sq - t - scale * F(".16")
    short = common - scale * (F(".43") + F(".14"))
    mixed = -scale * F(".31")
    check_floor("Kinetic coefficient", [[long, mixed], [mixed, short]],
                [".00183", ".00183"])
    print("Kinetic losses x 1.10 | coefficient > 0.00183 of total leading cost")


def displacement_test():
    """Test the short-wave displacement estimates over the full long box."""
    long_bulk, long_wall, short_bulk, short_wall = map(F, ("6.70", "1.60", "7", ".85"))
    reserve = F(14, 1000)
    for scale, multiplier in ((1, F("1.34")), (F("1.10"), F("1.36")),
                              (F("1.10"), F("1.34") * F("1.10"))):
        # Rounded slopes and averaged couplings of check_joint_estimates.py.
        bulk = multiplier * (
            (F(".20") + scale * F("5.806")) / 2
            + (F(".100") + scale * F(".074")) * long_bulk
            + (F(".014") + scale * F(".014")) * long_wall
            + F(".014") * short_wall
        ) / F(".90")
        wall = multiplier * (
            (F(".07") + scale * F(".529")) / 2
            + F(".0035") * long_bulk + F(".037") * long_wall
            + F(".014") * short_bulk
        ) / F(".845")
        if multiplier == F("1.474"):
            require(bulk > short_bulk and wall > short_wall, "Broad displacement test")
            status = "both bounds exceed the tested radii"
        else:
            require(bulk + reserve < short_bulk and wall + reserve < short_wall,
                    "Short motion including the neutral reserve")
            status = "both fit including the 0.014 reserve"
        print(f"Interaction scale {float(scale):.2f} | multiplier {float(multiplier):.3f} | "
              f"bulk {float(bulk):.6f}, wall {float(wall):.6f} | {status}")
    print("Exceeding a radius leaves this sufficient test inconclusive.")


if __name__ == "__main__":
    packet_test()
    kinetic_test()
    displacement_test()
