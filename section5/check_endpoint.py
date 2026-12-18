"""Appendix D.4. Derive the curvature identity and boundary terms for either outward normal.
Coordinates 0,...,9 lie on the wall. Coordinate 10 is z. Only z derivatives survive.
The wall metric has one timelike direction. Its intrinsic volume density is positive.
"""

from functools import lru_cache
import sympy as sp

if not __debug__:
    raise SystemExit("Enable assertions.")
z = sp.Symbol("z", real=True)
a, b, N = [sp.Function(k)(z) for k in ("a", "b", "N")]
ap, bp = a.diff(z), b.diff(z)
v = sp.exp(4 * a + 6 * b)
H = 4 * ap + 6 * bp
Q = 4 * ap**2 + 6 * bp**2
normal = 10
indices = range(11)
g = [-sp.exp(2 * a)] + [sp.exp(2 * a)] * 3 + [sp.exp(2 * b)] * 6 + [N**2]


def derivative(i, f):
    return sp.diff(f, z) if i == normal else sp.S.Zero


@lru_cache(None)
def connection(k, i, j):
    # Diagonal metric, including the normal lapse. No field equations are used.
    return (
        derivative(i, g[k]) * int(j == k)
        + derivative(j, g[k]) * int(i == k)
        - derivative(k, g[i]) * int(i == j)
    ) / (2 * g[k])


def ricci_diagonal(i):
    return sum(
        derivative(k, connection(k, i, i))
        - derivative(i, connection(k, k, i))
        + sum(
            connection(k, k, l) * connection(l, i, i)
            - connection(k, i, l) * connection(l, k, i)
            for l in indices
        )
        for k in indices
    )


R = sp.simplify(sum(ricci_diagonal(i) / g[i] for i in indices))
reduced = v * (H**2 - Q) / N
assert sp.simplify(N * v * R + 2 * sp.diff(v * H / N, z) - reduced) == 0
print("Ricci identity verified for arbitrary a, b and N.")
print("R =", sp.factor(R))
print("After removing the total derivative, N v R gives", sp.simplify(reduced))

# Differentiate the connections themselves in the Einstein-Hilbert surface term.
# Varying the metric used to contract delta Gamma would count a second variation.
variables = (ap, bp, N, a, b, N.diff(z))


def coefficients(expr):
    return sp.Matrix([sp.diff(expr, t) for t in variables])


def zero(vec):
    assert all(sp.simplify(t) == 0 for t in vec), vec


rows = {}
for eps in (-1, 1):
    eh = sp.zeros(len(variables), 1)
    for i in indices:
        eh += coefficients(connection(normal, i, i)) / g[i]
        eh -= coefficients(connection(i, normal, i)) / g[normal]
    eh *= v * eps * N
    # K_ij = -Gamma^z_ij n_z in the tangent directions.
    extrinsic = -eps * N * sum(connection(normal, i, i) / g[i] for i in range(normal))
    ghy = coefficients(2 * v * extrinsic)
    # Remove the positive factor v/N and keep the orientation visible.
    eh, ghy = [(t * N / v).applyfunc(sp.simplify) for t in (eh, ghy)]
    zero(eh - eps * sp.Matrix([-8, -12, 2 * H / N, -8 * ap, -12 * bp, 0]))
    zero(ghy - eps * sp.Matrix([8, 12, -2 * H / N, 8 * H, 12 * H, 0]))
    total = (eh + ghy).applyfunc(sp.simplify)
    zero(
        total
        - eps
        * sp.Matrix(
            [0, 0, 0, N * sp.diff(reduced, ap) / v, N * sp.diff(reduced, bp) / v, 0]
        )
    )
    print("Left" if eps == -1 else "Right", "endpoint, epsilon =", eps)
    print(
        "Columns  delta a', delta b', delta N, delta a, delta b   (delta N' vanishes)"
    )
    # The paper factors out epsilon as well as v/N.
    for label, t in [("Einstein-Hilbert", eh), ("GHY", ghy), ("Sum", total)]:
        oriented = [sp.expand(x) for x in t[:5]]
        factored = [eps * x for x in oriented]
        assert len(factored) == 5 and t[5] == 0
        if eps == -1:
            rows[label] = factored
        else:
            assert factored == rows[label]
        print(label, "including orientation", oriented)
        print(label, "with epsilon factored out as in the paper", factored)

# At fixed coordinate flux, rho is proportional to g^44 g^55.
# Vary -sqrt(-h) rho with respect to each independent log length.
fields = sp.symbols("u0:10")
area = sp.exp(sum(fields))
rho = sp.Symbol("rho0", positive=True) * sp.exp(-2 * (fields[4] + fields[5]))
stress = [sp.simplify(-sp.diff(area * rho, t) / (area * rho)) for t in fields]
curvature = [sp.simplify(t - sum(stress) / 9) for t in stress]
assert stress == [-1] * 4 + [1, 1] + [-1] * 4 and sum(stress) == -6
assert (
    curvature
    == [sp.Rational(-1, 3)] * 4 + [sp.Rational(5, 3)] * 2 + [sp.Rational(-1, 3)] * 4
)
assert sum(curvature[4:]) == 2 and 2 * curvature[0] == -sp.Rational(2, 3)
print("Mixed stress / rho_w", stress)
print("Principal curvatures / (kappa_11^2 rho_w)", curvature)
print("n(log u), k_6 in the same units", 2 * curvature[0], sum(curvature[4:]))
print("Appendix D.4 passed for both normals.")
