"""Exact algebra for the light wall sector of the twist-4 bundle.
Run with ordinary Python. See Projection.md for the lowering equation.
Matrix powers of S cycle modulo 3. No theta-series truncation is used.
"""

def perm_sign(p):
    return (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i+1:])


def transpose(a):
    return tuple(zip(*a))


def mul(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(r, c)) for c in zip(*b)) for r in a)


def S(j):
    return tuple(tuple(int((r-c-j) % 3 == 0) for c in range(3)) for r in range(3))


def test_projection():
    if not __debug__:
        raise SystemExit("Enable assertions to run the projection check.")
    # On Mat_3, tau intertwines with transpose. Its square is 1.
    # The other two arms swap by mutually inverse maps. det_27(tau)=+1.
    tdet = perm_sign([3*c+r for r in range(3) for c in range(3)])
    swapdet = perm_sign(list(range(9,18)) + list(range(9)))
    signs = [s for s in (-1,1) if s**9 * tdet * swapdet == 1]
    assert signs == [1]
    # On magnetic row 3, J_m, D_m and c_2 are +1. h has no action
    # on arm 23. Hence A=+transpose and Y=A^2 has unit phase.
    J = tuple(tuple(-int((r+c) % 3 == 0) for c in range(3)) for r in range(3))
    L, R = mul(S(1), J), mul(S(-1), J)
    def colour_B(mat):
        return mul(mul(L, transpose(mat)), transpose(R))

    # Exact relabelling of a term S^m exp(2 pi i m u/3) f(x+m/2).
    # For each generator, x'=eps*x+dx2/2, u'=eps*u, and the
    # bundle multiplier contains exp(2 pi i phase*u/3).
    # Matching the exponent requires m'=eps*(m+phase).
    # For the envelope we need 2x'+m'=eps*(2x+m), since f is even.
    maps = [
        ("A", -1, 0, 0, transpose),
        ("B",  1, 1, -1, colour_B),
        ("X",  1, 2, -2, lambda M: mul(mul(S(2),M),S(2))),
    ]
    actions = {}
    for name, eps, dx2, phase, colour in maps:
        assert dx2 + eps*phase == 0  # envelope identity for arbitrary x,m
        dest = [set(), set()]
        for m in range(6):  # complete residue system for colour AND orbital label
            M = S(m)
            # V: invariant under conjugation by S. U: D M D^-1 = zeta^m M.
            assert mul(S(1), M) == mul(M, S(1))
            assert all((r-c-m)%3 == 0 for r in range(3) for c in range(3) if M[r][c])
            assert colour_B(colour_B(M)) == mul(mul(S(2),M),S(2))
            target = eps*(m+phase)
            assert colour(M) == S(target)
            dest[m%2].add(target%2)
        assert all(len(d)==1 for d in dest)
        actions[name] = tuple(tuple(int(j in d) for d in dest) for j in range(2))
    I, exchange = ((1,0),(0,1)), ((0,1),(1,0))
    assert actions == {"A":I, "B":exchange, "X":I}
    # A reverses both coframe legs of the dangerous circular polarization.
    # B preserves both. Four times the projector is (I-A_orb)(I+B_orb).
    def add(a,b,sign):
        return tuple(tuple(x+sign*y for x,y in zip(r,t)) for r,t in zip(a,b))
    proj4 = mul(add(I,actions["A"],-1), add(I,actions["B"],1))
    assert proj4 == ((0,0),(0,0))
    return actions, proj4


if __name__ == "__main__":
    actions, proj4 = test_projection()
    print("Lowest orbital doublet", actions)
    print("Four times the spin-lowering projector at zero companion momentum", proj4)
    print("PASS. Neither lowest spin-lowering mode survives.")
