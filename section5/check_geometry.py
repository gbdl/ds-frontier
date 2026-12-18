"""Enclose homogeneous energy ratios and the winding response throughout §5.
Split ONLY the soft coordinate. Each interval still includes the full ball.
"""

import numpy as np
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_finite_well as well
import check_minimum as model


def charged_floor(lo, hi, D, wall_radius=2.10):
    """Adverse intervals in the single charged-polarization estimate.
    Same inequality as k3 in check_loop_ingredients, now over all geometries
    in the current slab and 1000 closed intervals of spin fraction xi.
    Apply once to the combined projected wave. Only the connection and
    field changes use wall_radius. Keep the pressure and residual fixed.
    """
    pi = np.pi
    X, Y, U, V, F, W, Z = hi
    kx, ky, ku = 2 * pi / hi[:3]
    p0 = 0.993 * np.sqrt(4 * pi / (3 * X * U))
    lam = 1.62 * p0
    la = .001 * wall_radius * np.sqrt(D * Z / pi)
    twist = 4 * F / (lo[0] * lo[1])
    low_sum = np.sqrt(
        lam**-4 + pi / (2 * kx * lam**3) + 1.203 * pi / (kx * ky**3) + 2 * 1.203 / ky**4
    )
    tail_sum = (
        4
        * np.sqrt(3 * X * Y * U * V / (32 * pi**2))
        * (1 + 1.011 * sum((pi / (2 * lo[:4])) ** 2) / ku**2)
    )
    edges = np.linspace(0, 1, 1001)
    phi = np.sqrt(1 - 6 * edges[:-1] / 7)
    q = p0 / phi
    cp = (1 + 1.62**2 * phi**2) * (low_sum + tail_sum)
    spin = 1.006 * edges[1:] / (0.986 * 7)
    tau = twist / q
    drift = la * np.sqrt(
        0.5774**2 * (0.75 * (pi / (np.sqrt(3) * kx * q)) ** 2 + 9.31e7 * cp)
        + 2 * 6.56e6 * cp
    )
    curl = np.sqrt(1 - spin - tau) - tau - drift
    assert np.all(curl > 0)
    field = np.sqrt(2) * (1 + 0.044) * (1.15 * la + 3e-12) * cp
    pressure = (np.sqrt(2) + tau + drift) * 1.05 * (0.0055 * phi + 2e-6 * np.sqrt(cp))
    return min((1 - 0.044) * curl**2 - spin - 1.03 * 0.044 * phi**2 - field - pressure)


def bounds(n=80):
    winds = model.images(1900 / 0.998)
    origin, axes, _ = well.reference_basis(winds)
    u, v, t, s, z = winds
    x, y, U, V, f, w, Z, alpha, beta, gamma = np.eye(10)
    tail = well.omitted_windings() * model.D_REF
    grid = np.linspace(*well.C_ENDS, n + 1)
    ratios = []
    import check_warp_overlap as warp

    independent = warp.neighborhood_axes(warp.winding_list())
    np.testing.assert_allclose(independent[:, 0], axes[:, 0], atol=1.0e-7)
    np.testing.assert_allclose(independent @ independent.T, axes @ axes.T, atol=1.0e-7)
    # Sizes of the original neutral wall displacement before further motion.
    # Orthogonal reference gradients as in check_classical_action.py.
    cases = [("box", 1.60, 1.82), ("sensitivity", 1.10, 1.41),
             ("nominal stationary", 1.03, 1.35)]
    for _, long_cap, radius in cases:
        size = np.hypot(long_cap, .85)
        assert size < radius
        # Retain the full-box commutator cost even at the smaller radii.
        assert 1.105 * .001 * size + .240 * .00245**2 < 1.15 * .001 * radius
    charged, reflections = [], []
    energies = []
    for left, right in zip(grid[:-1], grid[1:]):

        def range_of(vec):
            row = vec @ axes
            a, b = sorted([left * row[0], right * row[0]])
            width = well.T_RADIUS * np.linalg.norm(row[1:])
            return np.array([a - width, b + width])

        def term(coeff, vec):
            return coeff * np.prod(model.L_REF ** vec[:7]) * np.exp(range_of(vec))

        sx, sy, sg = [
            max(abs(d + range_of(vec)))
            for d, vec in zip(origin[7:10], (alpha, beta, gamma))
        ]
        Lu, Lv, Lf, Lw, Lz = [term(1, vec) for vec in (U, V, f, w, Z)]
        across = np.array(
            [(Lu[j] * u) ** 2 + (Lv[j] * v) ** 2 + (Lz[j] * z) ** 2 for j in (0, 1)]
        )
        along = np.array(
            [
                (Lw[j] * s) ** 2
                + np.maximum(0, Lf[j] * abs(t) + (2 * j - 1) * sg * Lw[1] * s) ** 2
                for j in (0, 1)
            ]
        )
        low, high = 16 * model.CAS * (across[::-1] + along[::-1]) ** (-5.5)
        Dlo, Dhi = low.sum(), high.sum() + tail

        # First-order cubic reflection phase on straight winding paths.
        # d_z^4 |R|^-9 / (9 |R|^-11), in units of |R|^-2.
        # The normal fraction is monotone in the normal length squared.
        other = across + along - (Lz[:, None]*z)**2
        zl, zh = (Lz[:, None]*z)**2 / ((Lz[:, None]*z)**2 + other[::-1])
        def refl(x):
            return abs(33 - 858*x + 2145*x*x)
        per = np.maximum(np.maximum(refl(zl),refl(zh)),refl(np.clip(.2,zl,zh)))
        per *= 1e6 * np.pi/Lz[0] / (across[0]+along[0])
        # Positive weighted average. For omitted windings use 1800
        # instead of 1900 and the largest possible polynomial, 1320.
        lim = 32.  # Center the weighted sum here. Test the resulting bound against 27 below.
        diff = np.maximum(low*(per-lim), high*(per-lim)).sum()
        diff += max(0, 1e6*np.pi/Lz[0]*1320/1800**2-lim)*tail
        reflections.append(lim+diff/(Dhi if diff<0 else Dlo))

        # Bound the weighted mean of (15-110 nu+143 nu^2)/8.
        # The omitted terms have nu in [0,1] and |coefficient| <= 6.
        lower, upper = across / (across + along[::-1])

        def polynomial(nu):
            return (15 - 110 * nu + 143 * nu**2) / 8

        small = polynomial(np.clip(55 / 143, lower, upper))
        large = np.maximum(polynomial(lower), polynomial(upper))

        # To prove |mean|<c, upper-bound the sum of weights*(+/-value-c).
        # Negative terms use the smallest admissible weight.
        def excess(values, c):
            return (
                np.maximum((values - c) * low, (values - c) * high).sum()
                + (6 - c) * tail
            )

        signed = max(excess(large, 0.77), excess(-small, 0.77))
        coeff = 0.77 + signed / (Dhi if signed <= 0 else Dlo)
        # Bound D more tightly by keeping its correlated change with the
        # monomials in the numerator. Work first without the fibre shear.
        mid = (left + right) / 2

        def width(row):
            return (right - left) / 2 * abs(
                row[..., 0]
            ) + well.T_RADIUS * np.linalg.norm(row[..., 1:], axis=-1)

        lengths = model.L_REF * np.exp(axes[:7, 0] * mid)
        entries = (lengths[2:, None] * winds) ** 2
        squared = entries.sum(axis=0)
        weights = 16 * model.CAS * squared ** (-5.5)
        Dcentre = weights.sum()
        proportions = entries / squared
        Drow = -11 * (np.sum(proportions * weights, axis=1) / Dcentre) @ axes[2:7]
        # Hoeffding's lemma: log sum p_i exp(t_i) is between mean(t)
        # and mean(t)+range(t)^2/8. Use once for a winding length
        # and again for the average over windings. The shear costs
        # at most 11 asinh(sg/2) by the singular values of a shear.
        spread = max(width(i - j) for i in axes[2:7] for j in axes[2:7])
        minus = 11 * np.arcsinh(sg / 2) + 5.5 * spread**2 / 2
        # Improve the upper estimate by using the actual weighted
        # variance of the linear slopes. Their mean is Drow.
        centered = -11 * np.einsum("ij,ik->jk", proportions, axes[2:7]) - Drow
        radius = width(centered)
        variance_bound = np.average(radius**2 * np.exp(radius), weights=weights)
        plus = 11 * np.arcsinh(sg / 2) + min(
            121 * spread**2 / 8, np.log1p(variance_bound / 2)
        )

        def scaled(scale, vec, exponent=0.5):
            return (
                scale
                * np.prod(lengths ** vec[:7])
                * Dcentre ** (-exponent)
                * np.exp(width(vec @ axes - exponent * Drow) + exponent * minus)
            )

        ell = scaled(8 * model.Q, -U - V - f - Z)
        detune = ell * max(abs(term(0.5 / model.Q, 2 * f - x - y + U + V + Z) - 1))
        flux1 = scaled(model.Q * (2/3), -x - V - w - Z) + ell * sx * sg
        flux2 = scaled(model.Q * model.N2, -y - U - w - Z) + ell * sy * sg
        flux3 = (
            scaled(model.Q * (79972 + 16 * 0.35**2), -x - y - f - Z)
            + ell * sx * sy
        )
        P = np.linalg.norm([detune, ell * sx, ell * sy, ell * sg, flux1, flux2, flux3])
        wall = scaled(2 * model.Q / 3, -Z - 2 * (x + U), 1) + scaled(
            2 * model.Q * (4 * 0.35) ** 2, -Z - 2 * (x + y), 1
        )
        k = term(2 * np.pi, -x)[0]
        gap = (
            Dcentre
            * (lengths[0] / (2 * np.pi)) ** 2
            * np.exp(width(Drow + 2 * axes[0]) + plus)
            + tail / k**2
        )
        ratios.append([P, wall, gap, coeff])
        lo, hi = np.array([term(1, row) for row in np.eye(10)[:7]]).T
        Dmax = Dcentre * np.exp(width(Drow) + plus) + tail
        assert Dcentre * np.exp(-width(Drow) - minus) > 1.479e-17
        energies.append([np.sqrt(Dmax), 1 / k])
        charged.append([charged_floor(lo, hi, Dmax, r) for _, _, r in cases])
    floors = np.min(charged, axis=0)
    print("Charged polarization, combined wave before losses at the nominal solution:", floors[-1])
    high_D, inverse_k = np.max(energies, axis=0)
    print("Upper sqrt(D), lower k:", high_D, 1 / inverse_k)
    assert high_D < 6.325e-9 and 1 / inverse_k > 3.18e-6
    from extra_mode_inputs import CHARGED_LOSS

    # Assume the long and short squared sizes sum to the charged gradient
    # cost. The entire loss matrix then costs at most its spectral norm.
    loss = np.linalg.norm(CHARGED_LOSS, 2)
    assert loss < .31483
    print("Including estimated interactions and further neutral motion, loss norm", loss)
    for (name, _, r), before, cap in zip(cases, floors, (.01679, .11066, .12244)):
        print(f"{name}, radius {r:.2f}, before {before:.8f}, after {before-loss:.8f}")
        assert before - loss > cap
    assert np.all(floors > [.33162, .42549, .43726])
    print("[Calculated here] First cubic wall phase on straight bulk windings, ppm <=",max(reflections))
    assert max(reflections) < 27.
    return np.max(ratios, axis=0)


if __name__ == "__main__":
    result = bounds()
    for name, value, cap in zip(
        ("|P0|/sqrt(D)", "wall energy/D", "D/k^2", "absolute winding coefficient"),
        result,
        (1.763, 0.395, 2.39e-6, 0.77),
    ):
        print(f"{name}: <= {value:.8g} (use {cap:g})")
        assert 0 <= value < cap
