"""Check B(c=1) directly in the paper's single smooth-bulk insertion model.
The wall amplitude is zero by reflection symmetry. Use the same ten other
coordinates and the same finite image set as check_barrier.py. A double
precision subtraction of B(1) and B(0) would lose the entire effect.
Refine both endpoints at each coefficient in 115 decimal digit arithmetic.
Only the initial guesses and the fixed inverse Hessian used to precondition
the iteration come from the ordinary double precision calculation.
The derivative of each elementary prefactor is taken by centered differences.
Arb here controls arithmetic precision. The test is numerical and gives no
interval bound on the differentiation error or on the omitted windings.
"""

import sys
from pathlib import Path

v = Path(__file__).resolve().parent
sys.path[:0] = [str(v), str(v / "survey")]
import numpy as np
from survey import ref, get, hess, origin, T, base
from flint import arb as R, arb_mat, ctx

ctx.dps = 115
cut = 2200
m, s, H, V, B, t, k = ref(cut)
pi = R.pi()
q = (2 * pi) ** 3
D = R(str(base.D_REF))
M = R(3) / 4
CAS = 256 * ((2 * pi) ** 8 / 2) * R(5.5).gamma() / (2 * pi**5 * pi.sqrt())
L = [R(str(r)) for r in base.L_REF]
half = R(1) / 2
# Exact half-integral windings and t-5s/6 in twelfths.
images = base.images(cut) * 12
np.testing.assert_allclose(images, np.rint(images), rtol=0, atol=1e-11)
u, vv, t, w, z = np.rint(images).astype("int64")
rays = list(zip(*[a.tolist() for a in [u * u, vv * vv, t * t, w * w, z * z, t * w]]))
print("cut", cut, "representatives", len(rays), flush=True)


def parts(x, c):
    X, Y, U, V, F, W, Z = [b * a.exp() for a, b in zip(x, L)]
    dx, dy, dw = x[7:]
    scale = (-sum(x[:7])).exp() / D
    a = 4 * F / (X * Y)
    e = 8 * q / (U * V * F * Z)
    n = 2 * q / 3
    tree = (
        (a - e) ** 2
        + e**2 * (dx**2 + dy**2 + dw**2)
        + (n / (X * V * W * Z) - e * dw * dx) ** 2
        + (n / (Y * U * W * Z) + e * dw * dy) ** 2
        + (79966 * q / (X * Y * F * Z) - e * dx * dy) ** 2
    ) / 4 + 2 * q / (3 * Z * (X * U) ** 2)
    insert = scale * (11 * a**4 / 4) ** 2 / (4 * M**6)
    return (
        scale * tree + c * insert,
        insert,
        [
            u / 144
            for u in (U * U, V * V, F * F, (1 + dw * dw) * W * W, Z * Z, 2 * F * W * dw)
        ],
        16 * CAS * scale,
        a / M,
    )


def vg(x, c):
    e, b, aa, k, h = parts(x, c)
    A, B, C, D, E, F = aa
    I = J = K = L = N = O = R(0)
    for i, j, l, n, o, p in rays:
        r = A * i + B * j + C * l + D * n + E * o + F * p
        w = 1 / (r**6 * r.sqrt())
        I += i * w
        J += j * w
        K += l * w
        L += n * w
        N += o * w
        O += p * w
    a = [I, J, K, L, N, O]
    # Sum of r^(-11/2) and the six moments needed in its first variation.
    b0 = sum(t * u for t, u in zip(aa, a))
    g = []
    d = R("1e-31")
    for i in range(10):
        y = x.copy()
        y[i] += d
        ep, _, ap, kp, _ = parts(y, c)
        y = x.copy()
        y[i] -= d
        em, _, am, km, _ = parts(y, c)
        g.append(
            (
                (ep - em)
                - (kp - km) * b0
                + R(5.5) * k * sum((u - v) * w for u, v, w in zip(ap, am, a))
            )
            / (2 * d)
        )
    return e - k * b0, g, b, h


def solve(seed, c, J):
    x = seed.copy()
    for step in range(15):
        e, g, u, h = vg(x, c)
        err = max(float(abs(t)) for t in g)
        if err < 1e-58:
            print(
                "c", c, "steps", step, "max gradient", err, "a/M", float(h), flush=True
            )
            return x, e, u
        dx = J * arb_mat([[t] for t in g])
        x = [(a - dx[i, 0]).mid() for i, a in enumerate(x)]
    raise ValueError(err)


def run(y):
    H = hess(lambda z: get(z, {}, 1.0, cut), y)
    J = arb_mat((np.dot(T, np.linalg.solve(H, T.T))).tolist())
    x, e, u = solve([R(float(z)) for z in origin + T @ y], 0, J)
    y, f, w = solve(x, 1, J)
    print("max coordinate shift", max(float(abs(a - b)) for a, b in zip(y, x)))
    return e, f, u


print("Minimum")
em, fm, um = run(m)
print("Saddle")
es, fs, us = run(s)
B = es - em
slope = (us - um) / B
diff = ((fs - fm) - B) / B
print("B0", float(B), "U(min)/B, U(saddle)/B", float(um / B), float(us / B))
print("slope", slope.str(17), "finite unit change", diff.str(17))
print("Finite bulk fraction", float(diff))
print("finite minus linear", (diff - slope).str(10))
assert B > 0 and len(rays) == 61415
np.testing.assert_allclose(
    [float(um / B), float(us / B)], [1.0658e-31, 4.341e-33], rtol=1e-4, atol=0
)
assert format(float(diff), ".3g") == "-1.02e-31"
# At a stationary point the second order coefficient in the energy is
# -grad(U)^T H^{-1} grad(U)/2. Compute it independently at double precision.
from survey import U


def second(y):
    g = U("B (Riem2)^2", y, cut)[1] / 0.75**6
    H = hess(lambda z: get(z, {}, 1.0, cut), y)
    return -np.dot(g, np.linalg.solve(H, g)) / (2 * float(B))


quadratic = second(s) - second(m)
print("Independent second order coefficient in B/B0", quadratic)
np.testing.assert_allclose(float(diff - slope), quadratic, rtol=3.0e-6, atol=0.0)
print("This last comparison measures nonlinearity with a fixed winding cutoff.")
