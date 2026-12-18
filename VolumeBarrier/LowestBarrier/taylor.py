"""Taylor arithmetic from the section5 supplement, restricted to the reusable
functions. The fixed-flux potential and enclosure are in check_escape.py.
"""

from itertools import combinations_with_replacement, product, combinations
from math import factorial

import numpy as np
from scipy.special import binom


import check_minimum as model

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
