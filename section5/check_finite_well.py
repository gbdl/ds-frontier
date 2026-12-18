"""Check the well in §5.3 and bound the corrected vacuum energy and H in §5.5.
See Methods.md for the normalization and the conditional 279 ppm input.

The computation uses fourth-order directional Taylor coefficients, polarization
to recover the symmetric tensors, and positive majorants for the omitted terms.
All arithmetic is ordinary floating point. NumPy and SciPy are sufficient.
"""

from itertools import combinations_with_replacement, product, combinations
from math import factorial
from pathlib import Path
import sys

from typing import NamedTuple
import numpy as np
from scipy.special import binom

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_minimum as model

C_ENDS = (-0.13, 0.18)
T_RADIUS = 0.05
DELTA_C = 0.002
RADIUS = np.hypot(T_RADIUS, DELTA_C)
WELL_PPM = 405
EPSILON = WELL_PPM / 1e6  # sufficient for existence, tested over a range of fluxes
EFT_PPM = 279  # conditional estimate from Table 3, checked by check_relaxation
V_RANGE = (4.2e-35, 9e-35)  # targets in M4^4, tested below
H_RANGE = (3.7e-18, 5.5e-18)  # targets in M4
UPPER_TRIAL = 0.001462
SHEARS = np.array([1.6234e-7, 9.95035e-6, -0.000604075])
SHORT_MIN = np.array([158.0, 106.0, 1150.0, 81.0, 177.0])
DIM = 10
ORDER = 4
FACT = np.array([factorial(i) for i in range(ORDER + 1)])
BINOM = np.array([binom(-5.5, i) for i in range(ORDER + 1)])


def poly_product(left, right):
    """Multiply two Taylor series through degree four. Coefficients may be arrays."""
    return [sum(left[j] * right[i - j] for j in range(i + 1)) for i in range(5)]


def exp_series(slope):
    return [slope**i / FACT[i] for i in range(5)]


class Polarization:
    """Recover symmetric multilinear forms from their diagonal polynomials."""

    def __init__(self):
        multis = [
            key
            for n in range(5)
            for key in combinations_with_replacement(range(DIM), n)
        ]
        key_index = {key: i for i, key in enumerate(multis)}
        self.directions = np.array([np.bincount(key, minlength=DIM) for key in multis])
        self.lookups = []
        for n in range(1, 5):
            rows = list(combinations_with_replacement(range(DIM), n))
            distinct = {key: i for i, key in enumerate(rows)}
            permutations = np.array(
                [distinct[tuple(sorted(key))] for key in product(range(DIM), repeat=n)]
            )
            subsets = [
                positions
                for size in range(n + 1)
                for positions in combinations(range(n), size)
            ]
            indices = np.array(
                [
                    [key_index[tuple(key[p] for p in pos)] for pos in subsets]
                    for key in rows
                ]
            )
            signs = np.array([(-1.0) ** (n - len(pos)) / FACT[n] for pos in subsets])
            self.lookups.append((permutations, indices, signs))

    def tensors(self, jets):
        values = [float(jets[0][0])]
        for n, (permutations, indices, signs) in enumerate(self.lookups, start=1):
            symmetric = np.dot(jets[n][indices], signs)
            values.append(symmetric[permutations].reshape((DIM,) * n))
        return values


def reference_basis(images):
    origin = np.r_[np.zeros(7), SHEARS, 0.0]
    # Auxiliary flux values choose coordinate axes ONLY. See Methods.md.
    hess = model.hessian(origin, images, n1=0.0, geff=79968.0)[:DIM, :DIM]
    ev, rows = np.linalg.eigh(hess)
    rows[:, 0] *= np.sign(rows[0, 0])
    rows[:, 1:] /= np.sqrt(ev[1:])
    return origin, rows, ev


def tree_terms(lengths, shears, rows, normalization):
    """Each term is coefficient times exp(linear slope) times zero to four shears."""
    X, Y, U, V, F, W, Z = lengths
    sx, sy, su, sv, sf, sw, sz = rows[:7]
    a = 4 * F / (X * Y)
    ell = 8 * model.Q / (U * V * F * Z)
    r2 = model.Q * model.N2 / (Y * U * W * Z)
    r3 = model.Q * 79964 / (X * Y * F * Z)
    sa, se = sf - sx - sy, -su - sv - sf - sz
    s2, s3 = -sy - su - sw - sz, -sx - sy - sf - sz
    sn = sa + se
    common = 1 / (4 * model.D_REF * normalization)
    raw = [(a * a, 2 * sa, ()), (-2 * a * ell, sa + se, ()), (ell * ell, 2 * se, ())]
    for i in range(3):
        raw.append((ell * ell, 2 * se, (i, i)))
    raw += [
        (r2 * r2, 2 * s2, ()),
        (2 * r2 * ell, s2 + se, (2, 1)),
        (ell * ell, 2 * se, (2, 2, 1, 1)),
        (r3 * r3, 2 * s3, ()),
        (-2 * r3 * ell, s3 + se, (0, 1)),
        (ell * ell, 2 * se, (0, 0, 1, 1)),
        (8 * model.Q / (3 * Z * (X * U) ** 2), -sz - 2 * sx - 2 * su, ()),
    ]
    return [
        (common * value, slope - sn, [(shears[i], rows[7 + i]) for i in indices])
        for value, slope, indices in raw
    ]


def exponential_term(coefficient, slope, factors, directions):
    """Exact directional jet and an absolute tail majorant on the radius-R ball."""
    jet = exp_series(np.dot(directions, slope))
    bound_slope = RADIUS * np.linalg.norm(slope)
    bound = exp_series(bound_slope)
    exact = np.exp(bound_slope)
    for constant, linear in factors:
        jet = poly_product(jet, [constant, np.dot(directions, linear), 0, 0, 0])
        maximum = RADIUS * np.linalg.norm(linear)
        bound = poly_product(bound, [abs(constant), maximum, 0, 0, 0])
        exact *= abs(constant) + maximum
    tail = abs(coefficient) * (max(0.0, exact - sum(bound)) + 5e-15 * exact)
    return np.asarray(jet) * coefficient, tail


def winding_tail(weights, direction_cosines, short_slopes, shear, shear_row):
    """Positive series for the Taylor remainder of the retained winding list."""
    spread = RADIUS * max(
        np.linalg.norm(x - y) for x in short_slopes for y in short_slopes
    )
    shear_slope = RADIUS * np.linalg.norm(shear_row)
    a = RADIUS * np.linalg.norm(np.dot(direction_cosines, short_slopes), axis=1)
    h = [0, abs(shear) * spread + shear_slope] + [
        abs(shear) * spread**i / FACT[i] for i in range(2, 5)
    ]
    hfull = abs(shear) * np.expm1(spread) + shear_slope
    twice = exp_series(2 * spread)
    centered = [0, 0] + [twice[i] / 4 for i in range(2, 5)]
    hsquared = poly_product(h, h)
    c = np.add(centered, poly_product(twice, np.add(h, hsquared)))
    cfull = (np.expm1(2 * spread) - 2 * spread) / 4 + np.exp(2 * spread) * (
        hfull + hfull**2
    )
    assert cfull < 1
    inverse = np.zeros(5)
    power = [1, 0, 0, 0, 0]
    for i in range(5):
        inverse += abs(BINOM[i]) * np.asarray(power)
        power = poly_product(power, c)
    full = np.exp(11 * a) * (1 - cfull) ** (-5.5)
    lower_degrees = sum(poly_product(exp_series(11 * a), inverse))
    return np.dot(weights, np.maximum(full - lower_degrees, 0) + 5e-14 * full)


def winding_jet(
    images, lengths, shear, shear_row, norm_value, short_slopes, directions
):
    """Exact jet via the first four moments of six quadratic metric coefficients."""
    U, V, F, W, Z = lengths[2:]
    u, v, t, s, z = images
    bu, bv, bf, bw, bz = U * u, V * v, F * t, W * s, Z * z
    r2 = bu**2 + bv**2 + (bf + shear * bw) ** 2 + bw**2 + bz**2
    weights = (16 * model.CAS / model.D_REF / norm_value) * r2 ** (-5.5)
    geometry = (
        np.column_stack((bu**2, bv**2, bf**2, bw**2, bz**2, 2 * bf * bw)) / r2[:, None]
    )
    cosines = geometry[:, :5].copy()
    cosines[:, 2] = (bf + shear * bw) ** 2 / r2
    remainder = winding_tail(weights, cosines, short_slopes, shear, shear_row)

    pair = (geometry[:, :, None] * geometry[:, None, :]).reshape(-1, 36)
    weighted = geometry * weights[:, None]
    m1 = np.sum(weighted, axis=0)
    m2 = np.dot(geometry.T, weighted)
    m3 = np.dot(pair.T, weighted)
    m4 = np.dot(pair.T, pair * weights[:, None])
    # The squared-length ratio on each ray is 1 + w dot (v1*t + ... + v4*t^4).
    # The w-diagonal and f-w cross coefficients include the changing shear.
    rays = np.dot(directions, short_slopes.T)
    dshear = np.dot(directions, shear_row)
    exps = exp_series(2 * rays)
    wall_diag = poly_product(
        exp_series(2 * rays[:, 3]), [1 + shear**2, 2 * shear * dshear, dshear**2, 0, 0]
    )
    cross = poly_product(exp_series(rays[:, 2] + rays[:, 3]), [shear, dshear, 0, 0, 0])
    changes = []
    for n in range(1, 5):
        components = exps[n].copy()
        components[:, 3] = wall_diag[n]
        changes.append(np.column_stack((components, cross[n])))
    a, b, c, d = changes
    aa = (a[:, :, None] * a[:, None, :]).reshape(-1, 36)

    def rowdot(x, y):
        return np.sum(x * y, axis=1)

    am2, aam3 = np.dot(a, m2), np.dot(aa, m3)
    jet = np.array(
        [
            np.full(len(directions), np.sum(weights)),
            BINOM[1] * np.dot(a, m1),
            BINOM[1] * np.dot(b, m1) + BINOM[2] * rowdot(am2, a),
            BINOM[1] * np.dot(c, m1)
            + 2 * BINOM[2] * rowdot(am2, b)
            + BINOM[3] * rowdot(aam3, a),
            BINOM[1] * np.dot(d, m1)
            + BINOM[2] * (2 * rowdot(am2, c) + rowdot(np.dot(b, m2), b))
            + 3 * BINOM[3] * rowdot(aam3, b)
            + BINOM[4] * rowdot(np.dot(aa, m4), aa),
        ]
    )
    assert np.isfinite(jet).all() and np.isfinite(remainder) and remainder >= 0
    return jet, remainder


def lower_bounds(tensors, remainder, omitted, dc):
    constant, gradient, quadratic, cubic, quartic = tensors
    cubic_norm = np.linalg.norm(cubic.reshape(DIM, -1), 2)
    quartic_norm = np.linalg.norm(quartic.reshape(DIM**2, -1), 2)
    penalty = cubic_norm * RADIUS + quartic_norm * RADIUS**2 + remainder / RADIUS**2
    q = quadratic - penalty * np.eye(DIM)
    floor = constant - abs(gradient[0]) * dc + min(q[0, 0], 0) * dc**2 - omitted
    tilt = np.linalg.norm(gradient[1:]) + 2 * dc * np.linalg.norm(q[0, 1:])
    stiffness = np.linalg.eigvalsh(q[1:, 1:])[0]
    candidates = [0.0, T_RADIUS]
    if stiffness > 0:
        candidates.append(np.clip(tilt / (2 * stiffness), 0, T_RADIUS))

    def transverse(radius):
        return stiffness * radius**2 - tilt * radius

    return floor + min(transverse(r) for r in candidates), floor + transverse(T_RADIUS)


def omitted_windings():
    # N(r) <= product(1+2r/L_min) also holds for the skew t lattice at fixed s.
    coeffs = np.polynomial.polynomial.polyfromroots(-SHORT_MIN / 2) * np.prod(
        2 / SHORT_MIN
    )
    return (
        11
        * model.CAS
        / model.D_REF
        * sum(a * 1900.0 ** (k - 11) / (11 - k) for k, a in enumerate(coeffs))
    )


class CellBound(NamedTuple):
    center: float
    allowance: float
    level: float
    bounds: tuple[float, float, float, float]


def checked_grid(label, cells, centers, allowance, level):
    """Summarize the domain and tolerance returned by the bound at every cell."""
    if (not cells or tuple(c.center for c in cells) != tuple(centers)
            or len(set(centers)) != len(cells)
            or any((c.allowance, c.level) != (allowance, level) for c in cells)):
        raise ValueError(f"{label}: cell coverage, allowance or trial level differs")
    actual = [float(c.center) for c in cells]
    print(f"{label} (allowance, centers, first, last, transverse radius):",
          cells[0].allowance, len(actual), min(actual), max(actual), T_RADIUS)


def axis_check(c, origin, rows, images, pol, omitted, *,
               epsilon=EPSILON, level=UPPER_TRIAL):
    """Lower bounds in this cell. Subtract a constant Einstein-frame energy
    before dividing by the varying positive normalization. The last result
    tests this level everywhere in the cell, including its interior.
    """
    shifts = c * rows[:, 0]
    lengths = model.L_REF * np.exp(shifts[:7])
    shears = origin[7:10] + shifts[7:]
    sn = -rows[[0, 1, 2, 3, 6]].sum(axis=0)  # log (a*ell)/(a0*ell0)
    norm_value = np.exp(c * sn[0])
    scaled_slopes = rows[2:7] + sn / 11
    wind, wind_rem = winding_jet(
        images, lengths, shears[2], rows[9], norm_value, scaled_slopes, pol.directions
    )
    jet = -(1 + epsilon) * wind
    rem = (1 + epsilon) * wind_rem
    for coefficient, slope, factors in tree_terms(lengths, shears, rows, norm_value):
        value, bound = exponential_term(coefficient, slope, factors, pol.directions)
        jet += value
        rem += bound
    # Check the constant jet against a direct sum of squares in the same units.
    x = origin.copy()
    x[:DIM] += shifts
    tree = model.tree(x, n1=0, geff=79964)
    direct = (
        tree.sum() - tree[2] - (1 + epsilon) * model.casimir(x, images)[0]
    ) / norm_value
    assert abs(direct - jet[0, 0]) < 1e-10
    omit = (1 + epsilon) * omitted * np.exp(RADIUS * np.linalg.norm(sn)) / norm_value
    floor = lower_bounds(pol.tensors(jet), rem, omit, DELTA_C)[0]
    trial, trial_rem = exponential_term(
        -level * np.exp(sum(shifts[:7])) / norm_value,
        rows[:7].sum(axis=0) - sn,
        [],
        pol.directions,
    )
    difference = pol.tensors(jet + trial)
    everywhere, side = lower_bounds(difference, rem + trial_rem, omit, DELTA_C)
    end = lower_bounds(difference, rem + trial_rem, omit, 0)[0]
    return CellBound(c, epsilon, level, (floor, side, end, everywhere))


def check_wilson_faces(images, rows, omitted):
    """Upper-bound X^2 Y^2 Z D using Jensen's inequality for each winding."""
    edges = np.linspace(*C_ENDS, 80)
    powers = np.array([2, 2, 0, 0, 0, 0, 1])
    slope = np.dot(powers, rows[:7])
    transverse = np.linalg.norm(rows[:, 1:], axis=1)
    maxima = []
    for left, right in zip(edges[:-1], edges[1:]):
        c, dc = (left + right) / 2, (right - left) / 2
        lengths = model.L_REF * np.exp(c * rows[:7, 0])
        pieces = (images.T * lengths[2:]) ** 2
        r2 = pieces.sum(axis=1)
        weight = 16 * model.CAS / model.D_REF * r2 ** (-5.5) * np.prod(lengths**powers)
        grad = slope - 11 * np.dot(pieces / r2[:, None], rows[2:7])
        variation = dc * abs(grad[:, 0]) + T_RADIUS * np.linalg.norm(
            grad[:, 1:], axis=1
        )
        first = np.dot(weight, grad)
        quadratic = np.dot(weight, 0.5 * np.exp(variation) * variation**2)
        max_shear = (
            abs(SHEARS[2] + c * rows[9, 0])
            + dc * abs(rows[9, 0])
            + T_RADIUS * transverse[9]
        )
        finite = (
            np.sum(weight)
            + dc * abs(first[0])
            + T_RADIUS * np.linalg.norm(first[1:])
            + quadratic
        )
        tail = (
            omitted
            * np.prod(lengths**powers)
            * np.exp(dc * abs(slope[0]) + T_RADIUS * np.linalg.norm(slope[1:]))
        )
        maxima.append(np.exp(11 * np.arcsinh(max_shear / 2)) * finite + tail)
    return 32 * model.Q * 0.35**2 / (model.D_REF * max(maxima)) * (1 - 1e-9)


def vacuum_bounds(origin, rows, images, pol, omitted, centers):
    """Enclose the minimum anywhere in the well, for the paper's flux tuple.

    Energies returned by value_gradient are in M4^2 D_ref. In l11 units
    M4^2 = prod(L_REF)/(16 kappa11^2), with 2 kappa11^2 = (2 pi)^8.
    The geometric, tail and flux sign checks in run() apply to both tests.
    """
    eps = EFT_PPM * 1e-6
    assert 0 < eps < EPSILON < 1
    assert (model.N1, model.N2, model.G_EFF) == (2/3, 2/3, 79966)
    m4sq = np.prod(model.L_REF) / (8 * (2*np.pi)**8)
    unit = model.D_REF / m4sq

    # At the central trial point sigma = b = 0. Dropping the positive tail
    # of the winding magnitude increases the upper estimate since eps < 1.
    retained = model.casimir(origin, images)[0]
    upper = unit * (model.tree(origin).sum() - (1-eps)*retained)

    # The lower estimate uses the worst sign and includes the omitted tail.
    # Test V_lower - V_RANGE[0] over the full ball at every center, not
    # just on the boundary. A separate calculation converts each positive
    # divided floor back to fixed Planck units using the smallest factor
    # in the cell. Its log is linear in these coordinates.
    log_factor = -rows[:7].sum(axis=0) - rows[[0, 1, 2, 3, 6]].sum(axis=0)
    spread = abs(log_factor[0])*DELTA_C + T_RADIUS*np.linalg.norm(log_factor[1:])
    lower, margin = np.inf, np.inf
    cells = []
    for c in centers:
        cell = axis_check(
            c, origin, rows, images, pol, omitted, epsilon=eps, level=V_RANGE[0]/unit
        )
        cells.append(cell)
        floor, _, _, excess = cell.bounds
        assert np.isfinite([floor, excess]).all() and floor > 0 and excess > 0
        factor_min = np.exp(c*log_factor[0] - spread)
        lower = min(lower, unit*factor_min*floor)
        margin = min(margin, excess)
    assert V_RANGE[0] <= lower <= upper <= V_RANGE[1]
    checked_grid("Vacuum grid", cells, centers, eps, V_RANGE[0]/unit)
    # Even rounding the energy limits first must give the stated H range.
    h_low, h_high = np.sqrt(np.array(V_RANGE)/3)
    assert H_RANGE[0] <= h_low <= h_high <= H_RANGE[1]
    print("Corrected minimum, conditional on the local EFT estimate in ppm =", EFT_PPM)
    print("Number of cells checked =", len(centers))
    print("D_ref / M4^2 =", unit)
    print("Minimum lower bound on excess above the quoted lower endpoint (divided units) =", margin)
    print("Cell lower bound and central trial upper bound on V_min/M4^4 =", lower, upper)
    print("Conservative V_min/M4^4 range =", *V_RANGE)
    print("H4/M4 limits from the quoted energy endpoints =", h_low, h_high)
    print("Conservative H4/M4 range =", *H_RANGE)


def run():
    images = model.images(1900 / 0.998)
    origin, rows, ev = reference_basis(images)
    omitted = omitted_windings()
    assert images.shape[1] == 29765 and omitted < 3.711e-6
    lows = np.minimum(
        C_ENDS[0] * rows[:, 0], C_ENDS[1] * rows[:, 0]
    ) - T_RADIUS * np.linalg.norm(rows[:, 1:], axis=1)
    highs = np.maximum(
        C_ENDS[0] * rows[:, 0], C_ENDS[1] * rows[:, 0]
    ) + T_RADIUS * np.linalg.norm(rows[:, 1:], axis=1)
    max_shears = np.maximum(abs(SHEARS + lows[7:]), abs(SHEARS + highs[7:]))
    assert np.all(model.L_REF[2:] * np.exp(lows[2:7]) >= SHORT_MIN)
    assert np.exp(-np.arcsinh(max_shears[2] / 2)) >= 0.998
    flux_slope = rows[2] + rows[3] - rows[0] - rows[1]
    log_floor = min(c * flux_slope[0] for c in C_ENDS) - T_RADIUS * np.linalg.norm(
        flux_slope[1:]
    )
    X, Y, U, V = model.L_REF[:4]
    lower_flux = (
        79964 * U * V / (8 * X * Y) * np.exp(log_floor) - max_shears[0] * max_shears[1]
    )
    assert lower_flux > 0  # decreasing g and setting beta=0 lower the flux energy
    print(
        "Winding representatives =",
        images.shape[1],
        "; omitted tail / D_ref =",
        omitted,
    )
    print("Basis eigenvalues =", ev)
    print("Lower r3/ell - dx*dy =", lower_flux)
    pol = Polarization()
    cvalues = np.linspace(*C_ENDS, 79)
    assert np.max(np.diff(cvalues)) / 2 < DELTA_C
    cells = [axis_check(c, origin, rows, images, pol, omitted) for c in cvalues]
    results = np.array([cell.bounds for cell in cells])
    assert np.isfinite(results).all()
    floor, side = results[:, :2].min(axis=0)
    ends = results[[0, -1], 2]
    beta = check_wilson_faces(images, rows, omitted)
    # At the trial point the flux squares are convex in n1 and geff.
    # The nonnegative omitted windings only lower this upper bound.
    D = model.casimir(origin, images)[0]
    shown = model.tree(origin)
    print("Flux 2 / leading Casimir magnitude at trial =", shown[3]/D)
    print("Displayed example upper trial / D_ref =", shown.sum()-(1-EPSILON)*D)
    corners = [(n, g) for n in (-2/3, 2/3) for g in (79964, 79972)]
    interior = max(model.tree(origin,n,g).sum()-(1-EPSILON)*D for n,g in corners)
    print("Flux 3 shift from 79966 to 79972 at trial, ppm =",
          1e6*(model.tree(origin,geff=79972)[4]-shown[4])/D)
    print("Upper central trial / D_ref =", interior, "<", UPPER_TRIAL)
    print("Positive floor in divided units =", floor)
    print("Side excess above upper trial =", side)
    print("End excesses above upper trial =", ends)
    print("Minimum beta-face gain in ppm of local Casimir >=", 1e6 * beta)
    assert beta * 1e6 > 924
    vacuum_bounds(origin, rows, images, pol, omitted, cvalues)
    assert interior < UPPER_TRIAL and min(floor, side, *ends) > 0 and beta > 2 * EPSILON
    checked_grid("Existence grid", cells, cvalues, EPSILON, UPPER_TRIAL)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    run()
