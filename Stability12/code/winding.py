"""Order-three moments of the homogeneous winding sum, with Arb ball arithmetic.
The rational template ellipsoid defines a finite sum. Tail estimates in means.py and check.py.
No precomputed moments or Hessian entries are needed. Run from this folder.
"""

from flint import arb as B, ctx
from itertools import combinations_with_replacement as multi
from math import isqrt

ctx.prec = 100


def inputs():
    L = list(
        map(
            B,
            "1682355.29 8276.37389 185.306608 122.617285 1243.52175 93.2368359 196.491773".split(),
        )
    )
    Lref = list(
        map(B, "1681871 8275.79 185.290139 122.606849 1243.45366 93.222734 196.476972".split())
    )
    shear = list(map(B, ".0000000883047 .00000994631 -.000603953 0".split()))
    D = B("2.58348126682962e-17")
    pi = B.pi()
    cas = 64 * (2 * pi) ** 8 * B(945) / 32 / pi**5  # Gamma(11/2) = 945 sqrt(pi)/32
    scale = B(1)
    for x, y in zip(Lref, L):
        scale *= x / y
    return L, Lref, shear, D, cas, scale


def moments(cut=4200):
    L, _, shear, D, cas, scale = inputs()
    U, V, F, W, Z = L[2:]
    # Fold u,v,z and simultaneous t,s reversal. Enumerate exact template
    # using periods in twelfths, so no floating point cutoff decisions.
    lim = (12 * cut) ** 2
    keys = [k for m in range(4) for k in multi(range(6), m)]
    recurrence = [(keys.index(k[:-1]), k[-1]) for k in keys[1:]]
    sums = [B(0) for k in keys]
    n = 0
    for s in range(1, 2 * cut // 81 + 1, 2):
        w = W * s / 2
        jmax = isqrt(lim - (6 * s * 81) ** 2) // 1150
        # j=12t-5s where t is half-integral, s twice a half integer
        for j in range(-jmax + (6 - 5 * s + jmax) % 12, jmax + 1, 12):
            h = F * j / 12 + shear[2] * w
            remain = lim - (6 * s * 81) ** 2 - (1150 * j) ** 2
            for u in range(1, isqrt(remain) // (6 * 158) + 1, 2):
                ru = remain - (6 * u * 158) ** 2
                for v in range(1, isqrt(ru) // (6 * 106) + 1, 2):
                    rv = ru - (6 * v * 106) ** 2
                    for z in range(1, isqrt(rv) // (6 * 177) + 1, 2):
                        terms = [
                            (U * u / 2) ** 2,
                            (V * v / 2) ** 2,
                            h * h,
                            w * w,
                            (Z * z / 2) ** 2,
                            h * w,
                        ]
                        inv = 1 / sum(terms[:5])
                        f = [x * inv for x in terms]
                        values = [inv**5 * inv.sqrt()]
                        for i, a in recurrence:
                            values.append(values[i] * f[a])
                        sums = [x + y for x, y in zip(sums, values)]
                        n += 1
    print("Winding representatives", n, flush=True)
    if cut == 4200:
        assert n == 1557006
    return {k: 16 * scale * cas / D * x for k, x in zip(keys, sums)}


if __name__ == "__main__":
    import json

    m = moments()
    with open("moments.json", "w") as f:
        json.dump({"".join(map(str, k)): v.str(27) for k, v in m.items()}, f, indent=2)
