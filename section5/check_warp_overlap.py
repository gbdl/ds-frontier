"""Reproduce the radius-16 OM5 warp-gradient bound in section 5.

Run: python3 check_warp_overlap.py    (Python 3 and NumPy; no input files.)
Lengths are proper periods on the cover, in eleven-dimensional Planck units.
The output bounds all geometries in the specified neighborhood. It uses the
periodic Poisson Green function with each point charge represented by a uniform
five-ball at the matching radius. This is an exterior matching prescription.
The estimates use ordinary double precision, with upper sums for quadrature.

The calculation proceeds in three steps: construct the reference metric
Hessian that defines the neighborhood, bound the oscillation of the Poisson
solution by integrating its heat kernel, then include the change in K due to
the adjustment of the flux and fibre connection. Only the final assertions
use the bounds quoted in the footnote.
"""

from math import ceil, gamma, log, pi, sqrt

import numpy as np


# Geometry, potential normalization and neighborhood used to define the test.
L0 = np.array(
    [1681871.0, 8275.79, 185.290139, 122.606849, 1243.45366, 93.222734, 196.476972]
)  # X,Y,U,V,F,W,Z
D0 = np.array([1.6234e-7, 9.95035e-6, -0.000604075])  # three orthonormal shears
Q = (2 * pi) ** 3
CASIMIR = 256 * (2 * pi) ** 8 / 2 * gamma(5.5) / (2 * pi**5.5)
ENERGY_UNIT = 2.58348126682962e-17
SOFT_RANGE = (-0.13, 0.18)
HARD_RADIUS = 0.05
WILSON_MAX = 0.35
MATCH_RADIUS = 16.0
HEAT_SPLIT = 6000.0  # heat time, in squared Planck lengths


def winding_list():
    """Half-integer windings; fold four signs and keep the relative t,s sign."""
    cutoff = 1900 / 0.998
    U, V, F, W, Z = 158.0, 106.0, 1150.0, 81.0, 177.0  # fixed list-defining lengths
    u, v, z = np.meshgrid(
        *(np.arange(0.5, cutoff / L, 1.0) for L in (U, V, Z)), indexing="ij"
    )
    u, v, z = u.ravel(), v.ravel(), z.ravel()
    base = (U * u) ** 2 + (V * v) ** 2 + (Z * z) ** 2
    pieces = []
    for s in np.arange(0.5, cutoff / W, 1.0):
        reach = sqrt(cutoff**2 - (s * W) ** 2) / F
        for t in np.arange(ceil(5 * s / 6 - reach - 0.5) + 0.5, 5 * s / 6 + reach, 1.0):
            f = t - 5 * s / 6
            use = base + (F * f) ** 2 + (W * s) ** 2 <= cutoff**2
            if use.any():
                pieces.append(
                    (
                        u[use],
                        v[use],
                        np.full(use.sum(), f),
                        np.full(use.sum(), s),
                        z[use],
                    )
                )
    return np.concatenate(pieces, axis=1)


def reference_energy(coords, windings):
    """Dimensionless homogeneous potential used to define the neighborhood axes.

    The reference Hessian convention is n1=0, n2=2/3, g_eff=79968, b=0.
    The physical flux sector enters the matched-profile correction below.
    """
    X, Y, U, V, F, W, Z = L0 * np.exp(coords[:7])
    dx, dy, dw = coords[7:]
    a, ell = 4 * F / (X * Y), 8 * Q / (U * V * F * Z)
    r2, r3 = Q * (2 / 3) / (Y * U * W * Z), Q * 79968 / (X * Y * F * Z)
    squares = (
        (a - ell) ** 2
        + ell**2 * (dx**2 + dy**2 + dw**2)
        + (ell * dw * dx) ** 2
        + (r2 + ell * dw * dy) ** 2
        + (r3 - ell * dx * dy) ** 2
    )
    wall = 2 * Q / (3 * Z * (X * U) ** 2)
    u, v, f, s, z = windings
    length2 = (
        (U * u) ** 2
        + (V * v) ** 2
        + (F * f + dw * W * s) ** 2
        + (W * s) ** 2
        + (Z * z) ** 2
    )
    casimir = 16 * CASIMIR * np.sum(length2 ** (-5.5))
    return np.exp(-sum(coords[:7])) * (squares / 4 + wall - casimir) / ENERGY_UNIT


def neighborhood_axes(windings):
    origin = np.r_[np.zeros(7), D0]
    directions = np.eye(10)

    def gradient(point):
        # Complex-step first derivative avoids subtracting two close energies.
        return np.array(
            [
                reference_energy(point + 1e-20j * d, windings).imag / 1e-20
                for d in directions
            ]
        )

    step = 1e-6
    hess = np.column_stack(
        [
            (gradient(origin + step * d) - gradient(origin - step * d)) / (2 * step)
            for d in directions
        ]
    )
    values, axes = np.linalg.eigh((hess + hess.T) / 2)
    assert np.all(values > 0)
    axes[:, 0] *= np.sign(axes[0, 0])  # positive X component of soft direction
    axes[:, 1:] /= np.sqrt(values[1:])
    return axes


def offsets(axes, weights):
    """Range of a linear combination of coordinate shifts on the interval times ball."""
    slope = weights @ axes
    ends = sorted(c * slope[0] for c in SOFT_RANGE)
    width = HARD_RADIUS * np.linalg.norm(slope[1:])
    return np.array([ends[0] - width, ends[1] + width])


def geometry_bounds(axes):
    """Maximize each log-linear expression over the full interval times ball."""
    x, y, u, v, f, w, z, dx, dy, dw = np.eye(10)

    def envelope(scale, powers):
        return scale * np.prod(L0 ** powers[:7]) * np.exp(offsets(axes, powers))

    periods = [envelope(1, axis)[1] for axis in (x, y, u, v, z)]
    source = -x - y - u - v - z  # c = 32q/(XYUVZ)
    cmax = envelope(32 * Q, source)[1]
    ratio = envelope(32 * Q / (2 * pi) ** 2, source + 2 * x)[1]  # c/k^2; k=2pi/X
    hx = envelope(32 * Q / 48, source + 2 * x)[1]  # c X^2/48

    # Bound the homogeneous residual |P_0|/k using the same squares as above,
    # now with |n1|<=2/3, n2=2/3 and g_eff+16 b^2 <= 79972+16(0.35)^2.
    a = envelope(4 / (2 * pi), f - y)[1]  # a/k
    ell = envelope(8 * Q / (2 * pi), x - u - v - f - z)[1]
    detune = ell * max(abs(envelope(4 / (8 * Q), 2 * f - x - y + u + v + z) - 1))
    sx, sy, sw = [
        max(abs(d + offsets(axes, axis))) for d, axis in zip(D0, (dx, dy, dw))
    ]
    r1 = envelope(Q * (2 / 3) / (2 * pi), -v - w - z)[1]
    r2 = envelope(Q * (2 / 3) / (2 * pi), x - y - u - w - z)[1]
    r3 = envelope(Q * (79972 + 16 * WILSON_MAX**2) / (2 * pi), -y - f - z)[1]
    residual = np.linalg.norm(
        [
            detune,
            ell * sx,
            ell * sy,
            ell * sw,
            r1 + ell * sw * sx,
            r2 + ell * sw * sy,
            r3 + ell * sx * sy,
        ]
    )
    return periods, cmax, ratio, hx, a, residual


def log_theta(period, time):
    """Upper bound log sum_n exp[-(4 pi n/L)^2 t]; the source repeats at L/2."""
    a = (4 * pi / period) ** 2 * time
    # Poisson summation exchanges a and pi^2/a; the faster series has b >= pi.
    b = np.maximum(a, pi**2 / a)
    first = np.exp(-b)
    # Bound the tail n>=4 by a geometric series, since (n+1)^2-n^2 >= 9.
    positive = first + first**4 + first**9 + first**16 / (1 - first**9)
    return np.maximum(0.0, 0.5 * np.log(pi / a)) + np.log1p(2 * positive)


def upper_integral(decreasing, start, stop):
    """Left-endpoint upper sum for a positive decreasing heat kernel."""
    n = ceil(log(stop / start) / 1e-4)
    times = np.geomspace(start, stop, n + 1)
    return np.sum(np.diff(times) * decreasing(times[:-1]))


def warp_range(periods, cmax, hx):
    # h = -c int_0^infty exp(t Delta)(rho-1) dt. The 32 image centers
    # lie on the half-period grid in the five transverse coordinates.
    # Each source harmonic has momentum components 4*pi*n/L. The product of theta
    # sums bounds the peak. In sheared coordinates each shifted Gaussian
    # sum is largest at zero shift (its Poisson-dual coefficients are positive).
    cap = Q / (8 * pi**2 * MATCH_RADIUS**5 / 15)  # one charge / five-ball volume

    def short_kernel(t):
        return np.minimum(cap, cmax * np.exp(sum(log_theta(L, t) for L in periods)))

    def other_modes(t):
        # Subtract the pure-x row before integrating. expm1 retains tiny tails.
        return (
            cmax
            * np.exp(log_theta(periods[0], t))
            * np.expm1(sum(log_theta(L, t) for L in periods[1:]))
        )

    short = cap + upper_integral(short_kernel, 1.0, HEAT_SPLIT)  # [0,1] <= cap
    gap2 = (4 * pi / max(periods[1:])) ** 2
    end = 60 / gap2
    # Every remaining mode has p^2 >= gap2, so the integrated exponential
    # tail is bounded by the heat sum at 'end' divided by gap2.
    other = upper_integral(other_modes, HEAT_SPLIT, end) + other_modes(end) / gap2
    # The pure-x point-source solution is -c X^2 B_2({2x-1/2})/8.
    # Its minimum is -hx, maximum hx/2; positive smoothing preserves the range.
    # The short-time piece lies in [-short,cmax*T]; other long modes in [-other,other].
    return short, other, short + cmax * HEAT_SPLIT + 1.5 * hx + 2 * other


def run():
    winds = winding_list()
    assert winds.shape == (5, 29765)
    periods, cmax, ratio, hx, a, residual = geometry_bounds(neighborhood_axes(winds))
    short, other, v = warp_range(periods, cmax, hx)
    h_bound = v + sqrt(v * v + v * ratio)
    # The linear source of delta K is d(delta e) wedge X_0 + de_0 wedge delta X.
    # Flux and curvature changes are complementary projections of h_x P_0;
    # their quadratic wedge vanishes (both contain dx). In units of k,
    # |de_0|/k <= a here and |X_0|/k <= a+residual by the triangle inequality.
    # Each corrected Fourier coefficient obeys |delta K_n| <=
    # hypot(a,a+residual)*residual*(k/p_x)^2*|(h_x)_n|. Taking a derivative
    # and using the probe Poincare inequality leaves k/|p_x| <= 1.
    # Sum |(h_x)_n| <= hx by the 1/n^2 series.
    adjustment = np.hypot(a, a + residual) * residual * hx
    c_ref = 32 * Q / np.prod(L0[[0, 1, 2, 3, 6]])
    k_ref = 2 * pi / L0[0]
    print(f"Reference Hessian: {len(winds[0])} winding representatives")
    print(f"Central geometry: c/k^2 = {c_ref / k_ref**2:.12g}")
    print(f"Whole neighborhood: c <= {cmax:.12g}, c/k^2 <= {ratio:.12g}")
    print(f"Short heat integral <= {short:.12g}; pure-x amplitude <= {hx:.12g}")
    print(f"Other long modes <= {other:.12g}; max h - min h <= {v:.12g}")
    print(f"Overlap coefficient for 1+h <= {h_bound:.12g}")
    print(
        f"Correction for K_* <= {adjustment:.12g}; total <= {h_bound + adjustment:.12g}"
    )
    assert ratio <= 0.10104**2 and v < 0.017173
    assert h_bound < 0.03886 and adjustment < 0.000004 and h_bound + adjustment < 0.039


if __name__ == "__main__":
    run()
