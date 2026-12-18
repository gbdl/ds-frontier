"""Run python3 check_flux_steps.py alongside check_minimum.py. Requires NumPy and SciPy.
Numerical check of the local reference minima at the end of §5.5.
Evaluates the Poisson-resummed winding sum at two splitting parameters.
Energies and slopes in units of 1e-36 M4^4. Hessian and gradient in the
fixed positive energy units of check_minimum.py, in log lengths, three
shears and the wall scalar. No bound on corrections in other sectors.
"""

import numpy as np
from scipy.special import gamma, gammaincc, expn
from scipy.optimize import root

if __package__:
    from . import check_minimum as c
else:
    import check_minimum as c

pi = np.pi
D = 200.0
nu = 5.5


def A(x):
    U, V, F, W, Z = c.L_REF[2:] * np.exp(x[2:7]) / D
    a = np.diag([U, V, F, W, Z])
    a[2, 3] = -5 * F / 6 + x[9] * W
    return a


def truncated(a, r2, shift):
    # Every vector with |a n| below the radius is inside this coordinate box.
    lim = np.ceil(np.linalg.norm(np.linalg.inv(a), axis=1) * np.sqrt(r2) + 1).astype(
        int
    )
    g = np.mgrid[tuple(slice(-i, i + 1) for i in lim)].reshape(5, -1) + shift
    return g[:, np.sum(np.einsum("ij,jk->ik", a, g) ** 2, axis=0) < r2]


def winding(split, exp_cut):
    # Mellin integral for |A n|^-11 split at t=split. Poisson summation
    # on the low-t side gives phase (-1)^sum(k), since all five indices
    # are half shifted. The low-t integral is split^3 E_4, finite at k=0.
    a = A(np.zeros(11))
    direct = truncated(a, exp_cut / split, 0.5)
    dual = truncated(np.linalg.inv(a).T, exp_cut * split / pi**2, 0.0)
    phase = 1.0 - 2.0 * (dual.sum(axis=0) % 2)
    print(
        "split, exponent cutoff, direct and dual counts",
        split,
        exp_cut,
        direct.shape[1],
        dual.shape[1],
    )

    def value(x):
        a = A(x)
        d = x[9]
        u, v, f, s, z = np.einsum("ij,jk->ik", a, direct)
        r = u * u + v * v + f * f + s * s + z * z
        high = gamma(nu) * gammaincc(nu, split * r) / r**nu
        hd = -gamma(nu + 1) * gammaincc(nu + 1, split * r) / r ** (nu + 1)
        hv = high.sum()
        hg = 2 * np.einsum(
            "ij,j->i",
            np.array([u * u, v * v, f * (f - d * s), s * s + d * s * f, z * z, f * s]),
            hd,
        )
        u, v, f, s, z = np.einsum("ij,jk->ik", np.linalg.inv(a).T, dual)
        r = u * u + v * v + f * f + s * s + z * z
        w = pi**2 / split
        fac = phase * pi**2.5 * split**3 / np.linalg.det(a)
        lv = np.sum(fac * expn(4, w * r))
        ld = -fac * w * expn(3, w * r)
        lg = 2 * np.einsum(
            "ij,j->i",
            np.array(
                [-u * u, -v * v, -f * f + d * f * s, -s * (s + d * f), -z * z, -f * s]
            ),
            ld,
        )
        lg[:5] -= lv
        g = np.zeros(11)
        g[[2, 3, 4, 5, 6, 9]] = hg + lg
        norm = c.CAS / c.D_REF / D**11 / gamma(nu)
        return norm * (hv + lv), norm * g

    return value


def energy(x, cas, gflux):
    v, g = cas(x)
    t = c.tree(x, geff=gflux - 2).sum() - v
    h = c.tree_derivatives(x, geff=gflux - 2).sum(axis=0) - g
    h[:7] -= t
    w = np.exp(-np.sum(x[:7]))
    return t * w, h * w


def hessian(x, cas, h, gflux):
    def col(dx):
        g = lambda x: energy(x, cas, gflux)[1]
        return (g(x - 2 * dx) - 8 * g(x - dx) + 8 * g(x + dx) - g(x + 2 * dx)) / (
            12 * h
        )

    m = np.column_stack([col(v * h) for v in np.eye(11)])
    return (m + m.T) / 2


def fit(start, cas, h, gflux):
    """Solve the stationarity equations and check the candidate minimum."""
    def gradient(z):
        return energy(z, cas, gflux)[1]

    def jac(z):
        return hessian(z, cas, h, gflux)

    ans = root(gradient, start, jac=jac, tol=2e-10)
    if not ans.success and ans.status == 5 and np.isfinite(ans.x).all():
        # The hybrid iteration can stall near a root at floating-point precision.
        # Retry from that point and require the same independent checks below.
        print(f"g={gflux}: hybrid solver stalled, retrying with Levenberg–Marquardt.")
        ans = root(gradient, ans.x, jac=jac, method="lm", tol=2e-10)
    if not ans.success:
        raise RuntimeError(f"g={gflux}: solver failed ({ans.message})")
    x = ans.x
    if not np.isfinite(x).all():
        raise RuntimeError(f"g={gflux}: nonfinite fields")
    E, grad = energy(x, cas, gflux)
    H = jac(x)
    if not (np.isfinite(E) and np.isfinite(grad).all() and np.isfinite(H).all()):
        raise RuntimeError(f"g={gflux}: nonfinite energy, gradient or Hessian")
    ev = np.linalg.eigvalsh(H)[0]
    res = np.max(np.abs(grad))
    if not (np.isfinite(ev) and ev > 1e-4 and res < 1e-8):
        raise RuntimeError(f"g={gflux}: minimum check failed ({ev=}, {res=})")
    step = np.max(np.abs(np.linalg.solve(H, grad)))
    if not step < 1e-8:
        raise RuntimeError(f"g={gflux}: Newton step too large ({step=})")
    return x, E, ev, res, step


def check(split, cut, h):
    conv = c.D_REF / (np.prod(c.L_REF) / 16 * 2 / (2 * pi) ** 8) * 1e36
    cas = winding(split, cut)
    x = np.zeros(11)
    vals = {}
    Ds = {}
    for gflux in [79968, 79976, *range(79960, 79855, -8)]:
        x, E, ev, res, step = fit(x, cas, h, gflux)
        vals[gflux] = conv * E
        Ds[gflux] = conv * cas(x)[0] * np.exp(-sum(x[:7]))
        X, Y, U, V, F, W, Z = c.L_REF * np.exp(x[:7])
        k = c.Q / (X * Y * F * Z)
        ell = 8 * c.Q / (U * V * F * Z)
        dx, dy, dw, b = x[7:]
        B = k * (gflux - 2 + 16 * b * b) - ell * dx * dy
        deriv = conv * B * k / 2 * np.exp(-sum(x[:7])) / c.D_REF
        delta = conv * (4 * B * k + 16 * k * k) * np.exp(-sum(x[:7])) / c.D_REF
        assert np.isfinite([vals[gflux], Ds[gflux], deriv, delta]).all()
        assert Ds[gflux] > 0 and deriv > 0
        if gflux == 79968:
            x0 = x.copy()
            print(
                "fixed",
                delta,
                "ppm",
                1e6 * delta / Ds[gflux],
                "279ppm",
                279e-6 * Ds[gflux],
                flush=True,
            )
        print(
            "step",
            gflux,
            vals[gflux],
            "Hmin",
            ev,
            "grad",
            res,
            "step",
            step,
            "slope",
            deriv,
            "local ppm",
            1e6 * vals[gflux] / Ds[gflux],
            "max dlogL",
            max(abs(x[:7] - x0[:7])),
            flush=True,
        )
    print(
        "steps at 79968 and zero",
        vals[79976] - vals[79968],
        vals[79864] - vals[79856],
        "ppm of base",
        1e6 * (vals[79976] - vals[79968]) / Ds[79968],
        flush=True,
    )

    for value, quoted in [
        (vals[79976] - vals[79968], 4.55),
        (vals[79856], -1.15),
        (vals[79864], 4.42),
        (vals[79864] - vals[79856], 5.57),
    ]:
        assert round(value, 2) == quoted


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    for split, cut, h in [(1.7, 65.0, 2e-5), (4.0, 85.0, 5e-5)]:
        check(split, cut, h)
    print("PASS reference flux steps at both winding splittings")
