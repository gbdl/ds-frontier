"""Reproduce the additions in Tables 3 and 4 of the paper.

Rows are the estimated contributions in Appendix C. "Bulk" in a force
column covers both the physical bulk fields and the external warp variation
with its own stationarity condition. A stiffness is a quadratic energy
coefficient (one half of the second derivative) in the specified gradient norm.
Individual rows illustrate the combined EFT estimates.
"""

from math import fsum
from typing import NamedTuple


class Estimate(NamedTuple):
    value_ppm: float
    long_bulk_force: float
    long_wall_force: float
    short_bulk_force: float
    short_wall_force: float
    bulk_cost: float
    wall_cost: float
    mixing_cost: float


# Costs in the last three columns are adverse changes to the quadratic form
# for long waves. The short-long mixed derivatives are given separately below.
ROWS = {
    "Local HW terms": Estimate(25, 1.0, 0.045, 1.26, 0.060, 0.035, 0.012, 0.009),
    "OM5 tidal response": Estimate(4, 0.15, 0.042, 0.22, 0.023, 0.026, 0.003, 0.007),
    "Wall one loop": Estimate(23, 0.56, 0.38, 1.29, 0.20, 0.015, 0.016, 0.015),
    "Bulk one loop": Estimate(90, 1.44, 0.056, 1.30, 0.031, 0.020, 0.007, 0.008),
    "Higher loops": Estimate(69, 1.15, 0.49, 0.77, 0.16, 0.026, 0.028, 0.022),
    "Local and threshold terms": Estimate(
        11, 0.19, 0.03, 0.76, 0.030, 0.007, 0.004, 0.003
    ),
    "Long-wavelength loops": Estimate(7, 0.17, 0.11, 0.19, 0.012, 0.002, 0.022, 0.004),
    "Normalization and other": Estimate(
        1, 0.014, 0.012, 0.016, 0.013, 0.002, 0.002, 0.002
    ),
}
# Long-short costs (bulk, wall, mixed), in the same row order.
# The first two columns modify the diagonal long-short couplings;
# mixed is used for both off-diagonal couplings.
LONG_SHORT = {
    "Local HW terms": (0.070, 0.012, 0.010),
    "OM5 tidal response": (0.020, 0.001, 0.004),
    "Wall one loop": (0.022, 0.013, 0.020),
    "Bulk one loop": (0.018, 0.006, 0.005),
    "Higher loops": (0.026, 0.017, 0.021),
    "Local and threshold terms": (0.009, 0.004, 0.003),
    "Long-wavelength loops": (0.003, 0.002, 0.006),
    "Normalization and other": (0.002, 0.002, 0.002),
}
assert ROWS.keys() == LONG_SHORT.keys()
CROSS = tuple(fsum(col) for col in zip(*LONG_SHORT.values()))
TOTAL = Estimate(*(fsum(column) for column in zip(*ROWS.values())))


def check_higher_loops():
    # Power-counting estimates, each approximate. Order as in the two tables.
    wall_lines = [35, 0.62, 0.47, 0.59, 0.15, 0.018, 0.026, 0.019, 0.021, 0.016, 0.019]
    bulk_only = [34, 0.53, 0.021, 0.18, 0.013, 0.008, 0.002, 0.003, 0.005, 0.001, 0.002]
    combined = [a + b for a, b in zip(wall_lines, bulk_only)]
    used = (*ROWS["Higher loops"], *LONG_SHORT["Higher loops"])
    assert all(
        round(x, 2 if 1 <= i <= 4 else 3) == y
        for i, (x, y) in enumerate(zip(combined, used))
    )
    print(
        "Higher loops: wall lines + bulk only, before rounding",
        [round(x, 3) for x in combined],
    )
    print(
        "Example sixth powers at .10 and .36 for wall scale .50:",
        (0.10 / 0.50) ** 6,
        (0.36 / 0.50) ** 6,
    )
    return wall_lines, bulk_only


if __name__ == "__main__":
    check_higher_loops()
    print(
        "These are EFT inputs. Last three columns give bulk, wall and mixed long-short costs."
    )
    print(
        "                       ppm     long(B,A)    short(B,A)    long(B,A,mix)      long-short"
    )
    for label, row in ROWS.items():
        print(f"{label:27s}", " ".join(f"{v:5.3f}" for v in (*row, *LONG_SHORT[label])))
    print("Combined EFT estimates:", TOTAL)
    print("Combined long-short costs:", CROSS)
    expected = [
        230,
        4.674,
        1.165,
        5.806,
        0.529,
        0.133,
        0.094,
        0.070,
        0.170,
        0.057,
        0.071,
    ]
    assert all(abs(v - w) < 1e-10 for v, w in zip((*TOTAL, *CROSS), expected))
