"""Selected wall and bulk loop and charged-mode checks at the reference fit."""

import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_minimum as model


def clifford_traces():
    def mm(a, b):
        # Explicit contraction avoids spurious floating-point status warnings
        # from this host's complex BLAS; all matrices here are small.
        out = np.einsum("ij,jk->ik", a, b, optimize=False)
        assert np.isfinite(out).all()
        return out

    eye = np.eye(2)
    sx = np.array([[0, 1], [1, 0]], complex)
    sy = np.array([[0, -1j], [1j, 0]])
    sz = np.diag([1.0, -1.0])

    def kron(xs):
        x = xs[0]
        for y in xs[1:]:
            x = np.kron(x, y)
        return x

    gam = []
    for k in range(5):
        for sig in [sx, sy]:
            gam.append(kron([sz] * k + [sig] + [eye] * (4 - k)))
    chir = np.eye(32, dtype=complex)
    for a in gam:
        chir = mm(chir, a)
    chir = (1j) ** 5 * chir
    p = (np.eye(32) + chir) / 2

    def gen(i, j):
        v = np.zeros((10, 10))
        v[i, j] = 1
        v[j, i] = -1
        return v, 0.5 * mm(gam[i], gam[j])

    def trace(gs, rot=False):
        v = np.diag([-1] * 4 + [1] * 6) if rot else np.eye(10)
        spin = mm(mm(mm(gam[0], gam[1]), gam[2]), gam[3]) if rot else np.eye(32)
        for a, b in gs:
            v = mm(v, a)
            spin = mm(spin, b)
        return float(
            np.real(np.trace(v) - (2 if not gs else 0) - 0.5 * np.trace(mm(p, spin)))
        )

    rng = np.random.default_rng(161)
    maxerr = 0.0
    for k in [0, 1, 2, 3]:
        for rep in range(15):
            gens = []
            for _ in range(k):
                v = np.zeros((10, 10))
                sp = np.zeros((32, 32), complex)
                for i in range(10):
                    for j in range(i + 1, 10):
                        c = rng.normal()
                        a, b = gen(i, j)
                        v += c * a
                        sp += c * b
                gens.append((v, sp))
            maxerr = max(maxerr, abs(trace(gens)))
    return dict(
        translation_trace_max_error_orders_0_to_3=maxerr,
        rotation_zero=trace([], True),
        rotation_one=trace([gen(0, 1)], True),
        rotation_two_example=trace([gen(0, 1), gen(2, 3)], True),
        translation_four_example=trace([gen(0, 1)] * 4),
    )


def k3(L, D):
    X, Y, U, V, F, W, Z = L
    kx, ky, ku = 2 * np.pi / np.array([X, Y, U])
    BL = 4 * np.pi / (3 * X * U)
    p0 = 0.993 * np.sqrt(BL)
    lam = 1.62 * p0
    la = 0.0021 * np.sqrt(D) / np.sqrt(np.pi / Z)
    a = 4 * F / (X * Y)
    ew = 0.044
    lc = np.sqrt(
        lam**-4
        + np.pi / (2 * kx * lam**3)
        + 1.203 * np.pi / (kx * ky**3)
        + 2 * 1.203 / ky**4
    )
    tc = (
        4
        * np.sqrt(3 * X * Y * U * V / (32 * np.pi**2))
        * (1 + 1.011 * sum((np.pi / (2 * np.array([X, Y, U, V]))) ** 2) / ku**2)
    )

    def calc(xi):
        phi = np.sqrt(1 - xi + xi / 7)
        q = p0 / phi
        cp = (1 + lam * lam / q**2) * (lc + tc)
        y = 1.006 * xi / (0.986 * 7)
        tau = a / q
        u = la * np.sqrt(
            0.5774**2 * ((3 / 4) * (np.pi / (np.sqrt(3) * kx * q)) ** 2 + 9.31e7 * cp)
            + 2 * 6.56e6 * cp
        )
        return (
            (1 - ew) * (np.sqrt(1 - y - tau) - tau - u) ** 2
            - y
            - 1.03 * ew * phi**2
            - np.sqrt(2) * (1 + ew) * (1.15 * la + 3e-12) * cp
            - (np.sqrt(2) + tau + u) * 1.05 * (0.0055 * phi + 2e-6 * np.sqrt(cp))
        )

    sol = minimize_scalar(calc, bounds=(0, 1), method="bounded")
    vals = [(calc(z), z) for z in [0, 1, sol.x]]
    v, z = min(vals)
    return {
        "minimum_bound": v,
        "xi": z,
        "BL": BL,
    }


def ir(G=2.15e-7, A=0.0164, E=1.24e-5):
    T = 2.35e6
    t4 = 2.5e7
    eta = 0.83
    epsilon = 3.32e-8
    delta = 0.81

    def measure(x):
        return np.exp(epsilon * T * x) / x**3

    def m(x):
        return 1 / (np.e * (x - eta))

    def integ(f):
        return quad(lambda x: measure(x) * f(x), 1, t4 / T, epsabs=1e-12)[0]

    v1 = integ(
        lambda x: (
            0.6
            * G
            * x
            * x
            * T
            * (2.65 * A) ** 2
            * ((m(x) + 1 / x) / 0.33 + 2 / (delta * x))
        )
    )
    v2 = integ(lambda x: 0.6 * G * (x * T * E) ** 2)
    vector = (np.sqrt(v1) + np.sqrt(v2)) ** 2
    # Fermion square comparison: four K_j from signed-root sum.
    fermion = integ(
        lambda x: (
            0.4
            * G
            * x
            * x
            * T
            * 4
            * (1.17 * A) ** 2
            * (m(x) + 1 / x + epsilon * T + 2 / (delta * x))
        )
    )
    seagull = integ(lambda x: G * (x * T) * (3 * A * A))
    return dict(vector_ghost=vector, fermion_square=fermion, seagull=seagull)


def main():
    # The 3800 winding cutoff sets the geometry. The shorter list reproduces
    # the loop diagnostic. model.images returns t already shifted by -5s/6.
    fields = model.fit(model.images(3800.0))
    lengths = model.L_REF * np.exp(fields[:7])
    X, Y, U, V, F, W, Z = lengths
    windings = model.images(1900 / 0.998)
    D = model.D_REF * model.casimir(fields, windings)[0]
    u, v, t_shifted, s, z = windings
    short_square = (U * u) ** 2 + (V * v) ** 2 + (Z * z) ** 2
    r2 = short_square + (F * t_shifted + fields[9] * W * s) ** 2 + (W * s) ** 2
    fraction = short_square / r2
    weights = r2 ** (-5.5)
    response = np.average(
        (15 - 110 * fraction + 143 * fraction**2) / 8, weights=weights
    )
    amplitude = 32 * model.Q * X / (Y * U * V * Z)
    casimir_shift = -1e6 * response * amplitude**2 / 11520
    print(
        f"Leading short-cycle Casimir response to the pure-x Poisson field: {casimir_shift:.5f} ppm"
    )
    traces = clifford_traces()
    charged = k3(lengths, D)
    infrared = ir()
    print("Polarization traces:", traces)
    print("Charged wall fluctuation at the fitted geometry:", charged)
    print("Long-wavelength wall loop quadratic estimates:", infrared)
    assert abs(casimir_shift + 4.4742) < 0.001
    assert traces["translation_trace_max_error_orders_0_to_3"] < 1e-10
    assert abs(charged["minimum_bound"] - 0.33395) < 0.0001
    assert abs(infrared["vector_ghost"] - 0.00815645) < 1e-7


if __name__ == "__main__":
    main()
