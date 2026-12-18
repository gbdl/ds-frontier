"""Wall heat-kernel estimates for Appendix C. See Methods.md.
Diagnostic: includes both choices of rough-background terms in the value row.
No network access. Does not stand for the full physical determinant.
"""

import numpy as np
from scipy.integrate import simpson
import sys
import json


def theta(a, b=0):
    if a < 1:
        n = np.arange(1, max(2, int(np.sqrt(40 * a) / np.pi) + 2))
        return np.sqrt(np.pi / a) * (
            1
            + 2 * np.sum(np.cos(2 * np.pi * n * b) * np.exp(-np.pi * np.pi * n * n / a))
        )
    n = np.arange(
        int(np.floor(-b - np.sqrt(40 / a))) - 1, int(np.ceil(-b + np.sqrt(40 / a))) + 2
    )
    return np.sum(np.exp(-a * (n + b) ** 2))


def fw(t, half):
    ans = 0.0
    for r in range(6):
        s = r + (0.5 if half else 0.0)
        ans += theta((6 * 85 * 0.998) ** 2 / (4.6 * t), s / 6) * theta(
            (1196 * 0.998) ** 2 / (4.6 * t), (0.5 if half else 0) - 5 * s / 6
        )
    return ans


def at(t, rotation, rough_value=True, *, short_probes=False):
    lo = np.array([1492000.0, 7648.0, 175.0, 115.0])
    hi = np.array([1972000.0, 9069.0, 199.0, 132.0])
    if rotation:
        count = (4.6 * np.pi * t) ** 2 / np.prod(lo) * fw(t, True)
        r = np.sqrt(
            np.prod(
                [L / np.sqrt(4.6 * np.pi * t) * theta(L * L / (4.6 * t)) for L in hi]
            )
        )
        c1, c2, c3 = 24, 136, 8
    else:
        count = (
            np.prod([theta(L * L / (4.6 * t)) for L in lo]) * fw(t, False)
            - 1
            + (t >= 1e4)
        )
        count = max(0, count)
        r = 1.0
        c1, c2, c3 = 32, 202, 9

    def hnorm(p):
        opts = [1.15e-5]
        if p <= 2:
            opts.append(5.5e-8 * r ** (2 / 2))
        if p <= 4:
            opts.append(3.4e-7 * r ** (2 / 4))
        else:
            opts.append((3.4e-7) ** (4 / p) * (1.15e-5) ** (1 - 4 / p) * r ** (2 / p))
        return min(opts)

    def knorm(p):
        return min(7.3e-7, 1.61e-10 ** (2 / p) * 7.3e-7 ** (1 - 2 / p) * r ** (2 / p))

    Th = c1 * np.sqrt(t)

    def w(p):
        return Th * (1.25e-6 + 2.8 * hnorm(p)) + t * (5.8e-8 + knorm(p))

    def e(p):
        return 2.2 * t * knorm(p)

    g12 = 8 * 6.325e-9 * r * np.sqrt(7)
    g36 = 8 * 6.325e-9 * r * np.sqrt(23)
    G = r * 6.325e-9 / np.sqrt(np.pi / 209)
    U12 = (3.25 * Th + 2.75 * t * 0.12) * g12
    U36 = (3.25 * Th + 2.75 * t * 0.36) * g36
    R12 = 4 * t * 0.12 * g12
    R36 = 4 * t * 0.36 * g36
    m = 0.014 * U12 + 0.007 * U36 + t * (7 * 1.25) * G * (0.0022 + 0.00085)
    er = 0.014 * R12 + 0.007 * R36
    if not rough_value:
        m = 0.0
        er = 0.0
    AQ = t * 1.6 * 0.348 * 2.45 * G
    AQ2 = t * 1.6 * 0.348 * r * 7e-6
    Pu = 0.055 * (c2 + c3 * 0.12 * np.sqrt(t))
    PQ = 0.348 * (0.054 * Th + 0.00035 * t)
    if rotation:
        A = w(2) + e(2) + m + er
        B = A + 0.75 / 4
        v = 0.35 * t * knorm(2) + 0.75 * er / 4 + A * A / 2
    else:
        A = w(6) ** 3 / 6 + w(4) * e(4) + m + er
        B = w(4) ** 2 / 2 + e(2) + m + er
        v = (
            w(4) ** 4 / 24
            + w(4) ** 2 * e(2) / 2
            + e(2) ** 2 / 2
            + (w(6) ** 3 / 6 + w(4) * e(4)) * m
            + (w(4) ** 2 / 2 + e(2)) * er
            + (m + er) ** 2 / 2
        )
    if short_probes:
        # Change the two test waves only; keep the background terms m and er.
        U12, R12 = U36, R36
        Pu = 0.24 * (c2 + c3 * 0.36 * np.sqrt(t))
        PQ = 0.348 * (0.10 * Th + 0.00035 * t)
    u1 = A * U12 + B * R12
    q1 = A * AQ
    u2 = (U12 + R12) ** 2 / 2
    q2 = A * AQ2 + AQ**2 / 2
    uq = (U12 + R12) * AQ
    coeff = np.array(
        [
            v,
            u1 + v * Pu,
            q1 + v * PQ,
            u2 + u1 * Pu + v * Pu * Pu / 2,
            q2 + q1 * PQ + v * PQ * PQ / 2,
            (uq + u1 * PQ + q1 * Pu + v * Pu * PQ) / 2,
        ]
    )
    kap = (2 * np.pi) ** 8 / 2
    measure = (
        4 / 187 * 248 * 20 * kap / 2 / (4 * np.pi) ** 5 / (1.479e-17) * t**-5 * count
    )
    return coeff * measure


if __name__ == "__main__":
    out = {}
    for rough in [True, False]:
        all_parts = []
        for rot in [False, True]:
            bins = []
            for a, b in [(1.0, 1e4), (1e4, 3e5), (3e5, 2.35e6)]:
                ts = np.geomspace(a, b, 801)
                vals = np.array([at(t, rot, rough) for t in ts])
                val = simpson(vals, x=np.log(ts), axis=0) * np.array(
                    [1e6, 1e3, 1e3, 1, 1, 1]
                )
                bins.append(val.tolist())
            all_parts.append(bins)
        arr = np.array(all_parts)
        out[str(rough)] = {
            "by_type_and_time": arr.tolist(),
            "sum": arr.sum(axis=(0, 1)).tolist(),
        }
    np.testing.assert_allclose(
        out["True"]["sum"][:3], [8.11676, 0.28005, 0.160343], rtol=1e-4
    )
    for label, row in out.items():
        print("Allow displaced-profile insertions:", label)
        print("ppm, bulk slope, wall slope, bulk loss, wall loss, mixed:", row["sum"])
    if "--details" in sys.argv:
        print(json.dumps(out, indent=2))
