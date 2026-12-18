"""Run from this directory. The default check recomputes the winding sums."""

from winding import moments
from modes import modes, disks
from joint import *
import json, sys

if not __debug__:
    raise SystemExit("Please enable assertions.")
if sys.argv[1:] == ["--cached"]:
    print("Using supplied winding intervals.")
    mom = {tuple(map(int, k)): B(v) for k, v in json.load(open("moments.json")).items()}
else:
    assert not sys.argv[1:]
    mom = moments()
test_means(mom)
test_source()
for disk in disks():
    even, peak = modes(*disk)
    pmax = B("2.45e-7")
    C, warp = test_profiles(pmax, peak)
    ln, err, mixed = test_joint(pmax, even, peak)
    A = B(".98") - 2 * err[2]
    show(
        "Hessian: mean floor, profile floor, cross ceiling, reversed warp floor",
        [A, C, mixed, warp],
    )
    assert A > B(".97") and C > B(".19") and mixed < B(".14") and warp > B("2.9")
    # Inward forces in the two balls, reversing the warp equation.
    dy = (B("4e-7") + err[1]) / B(".98")
    ds = u * ln[0] / C
    assert dy < radius and u * ds < pmax and warp > C
    assert dy < B("1.4e-5") and u * ds < B("2.3e-7")
    assert (B("2.38") * dy).exp() - 1 < B("34e-6")
    assert B(".021") * dy < B("3e-7")
    assert Y / (2 * X) * u * ds < B("6e-10")
    show(
        "Shifts: rescaled means, joint profile norm incl. warp, original gradient norm",
        [dy, ds, u * ds],
    )
    # Positivity in the original homogeneous units. ||R||<8.
    beta = B(".013")
    assert B(".97") > 64 * beta and (B(".97") - 64 * beta) * (B(".19") - beta) > B(".14") ** 2
    energy = B(".001") - B("4e-7") * radius - err[0]
    assert energy > B(".000999")
    show("Energy floor in D_ref units", energy)
    print("PASS. Unique stationary point in the test region. Constrained Hessian > 0.013 I.")
    if peak <= 420:
        from wall import wall_test

        wall_test(peak, u * ds)
