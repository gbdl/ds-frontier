"""Classical inverse-K sensitivity in the twist-four mean-field well.

Run with Python 3 and NumPy. No external data files are needed.
Adapted from the section 5 reader checks check_warp_overlap.py,
check_flux_square.py and check_classical_remainder.py. Reuses their winding, cylinder,
heat-kernel, constrained long-x fit and wall estimates. Recomputes the
upper bounds for the class of regularizations described below, including
the feedback on K from the Bianchi identity. Uses ordinary double precision.

Represent each OM5 by the same nonnegative, radial, normalized density of
radius R, in flat reference transverse proper lengths. Use the same density
for signed charge and BPS tension. The centers, periods and mean K stay
fixed. The bounds use only positivity, preserved shifts/reflections,
disjoint balls, and a peak at most b times 1/Vol(B_R). The short-time
heat-kernel bound is capped by this peak times the single source charge.
All Fourier bounds use that the Fourier transform of a probability measure
has modulus at most one. The pure-x envelope is preserved by convolution.
For the parabolic density proportional to (1-r^2/R^2)_+, b = 7/2 from
normalization in five dimensions. The largest cap for 7 <= R <= 16 and
1 <= b <= 7/2 is at R=7, b=7/2, giving a common bound for this entire
range. The quartic weight (1-r^2/R^2)_+^2 has b=63/8.

Report the excess bulk square above the mean square on the fitted fields
and the absolute correction to the wall magnetic energy. Units are ppm
of the positive leading Casimir magnitude at the same mean fields. The
common Einstein normalization cancels. We also report an upper bound for
the absolute linear coefficient and a lower bound for the quadratic
coefficient for a zero-mean delta P of rms |P0| at fixed K and frame, in
units |P0|^2. These test that single square. They do not include variation
of the frame, the independent external warp or the rest of the energy.
The final tests bound the energy DIFFERENCE using the same trial flux,
circle connections, and wall connection for both sources. They use the
exact Poisson transfer described in transfer_bounds(). The last three rows
formally extend the two-derivative model to balls a few Planck lengths in
radius, as mathematical stress tests only. These calculations do not
determine microscopic couplings or repeat the full stability proof.
"""

from math import ceil, exp, floor, gamma, hypot, log, pi, sqrt
from typing import NamedTuple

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
AXIAL_CUTOFF = 0.10  # proper momentum in inverse Planck units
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


def geometry_bounds(axes):
    """Maximize each log-linear expression over the full interval times ball."""
    x, y, u, v, f, w, z, dx, dy, dw = np.eye(10)

    def offsets(weights):
        slope = weights @ axes
        ends = sorted(c * slope[0] for c in SOFT_RANGE)
        width = HARD_RADIUS * np.linalg.norm(slope[1:])
        return np.array([ends[0] - width, ends[1] + width])

    def envelope(scale, powers):
        return scale * np.prod(L0 ** powers[:7]) * np.exp(offsets(powers))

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
    sx, sy, sw = [max(abs(d + offsets(axis))) for d, axis in zip(D0, (dx, dy, dw))]
    r1 = envelope(Q * (2 / 3) / (2 * pi), -v - w - z)[1]
    r2 = envelope(Q * (2 / 3) / (2 * pi), x - y - u - w - z)[1]
    r3 = envelope(Q * (79972 + 16 * 0.35**2) / (2 * pi), -y - f - z)[1]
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


def warp_range(periods, cmax, hx, radius, peak_factor):
    # h = -c int_0^infty exp(t Delta)(rho-1) dt. The 32 image centers
    # lie on the half-period grid in the five transverse coordinates.
    # Each source harmonic has momentum components 4*pi*n/L. The product of theta
    # sums bounds the peak. In sheared coordinates each shifted Gaussian
    # sum is largest at zero shift (its Poisson-dual coefficients are positive).
    cap = Q * peak_factor / (8 * pi**2 * radius**5 / 15)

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


class ProfileBounds(NamedTuple):
    non_x_rms: float
    x_tail_rms: float
    delta_k_rms: float
    k_min: float
    k_max: float
    mismatch: float
    source_density: float
    grad_h_rms: float
    mean_flux_over_gap: float


def profile_bounds(axes, radius, peak_factor):
    """Uniform bounds for the matched fields on the specified mean-field cylinder."""
    lengths, c, ratio, hx_peak, a, residual_flux = geometry_bounds(axes)
    short, other, oscillation = warp_range(lengths, c, hx_peak, radius, peak_factor)

    # <|grad h|^2> = -c <h (rho-1)> <= c osc(h), since rho has mean 1.
    # Off the pure-x row, the source harmonic carries >= 4 pi / L_perp.
    transverse_gap = 4 * pi / max(lengths[1:])
    grad_h_rms = sqrt(c * oscillation)
    non_x_rms = grad_h_rms / transverse_gap

    # On the source lattice p_n=4 pi n/X, and |h_n| <= c / p_n^2.
    # Positive unit-normalized core smoothing cannot enlarge a coefficient.
    # Sum the squares of both signs beyond the retained range, bounding
    # sum_{n>N} n^-4 by the integral from N to infinity.
    x_lower_log = (
        min(edge * axes[0, 0] for edge in SOFT_RANGE)
        - HARD_RADIUS * sum(axes[0, 1:] ** 2) ** 0.5
    )
    x_lower = L0[0] * exp(x_lower_log)
    kept = floor(AXIAL_CUTOFF * x_lower / (4 * pi))
    x_tail_rms = (ratio / 4) * sqrt(2 / (3 * kept**3))

    # Bianchi equation for the correction to K, as in check_warp_overlap.
    # Each retained harmonic has (k/p_n)^2 <= 1/4, where k=2 pi/X.
    # Pure-x point-source Bernoulli profile: rms = peak / sqrt(5).
    multiplier = hypot(a, a + residual_flux) * residual_flux / 4
    delta_k_rms = multiplier * hx_peak / sqrt(5)
    delta_k_peak = multiplier * hx_peak
    k_min = 1 - short - other - hx_peak - delta_k_peak
    k_max = 1 + c * HEAT_SPLIT + other + hx_peak / 2 + delta_k_peak

    # P_* = (1 + fitted h_x) P0 and K_* = 1 + h + delta K.
    # The first two omitted pieces have disjoint Fourier support.
    mismatch = hypot(non_x_rms, x_tail_rms) + delta_k_rms
    return ProfileBounds(
        non_x_rms,
        x_tail_rms,
        delta_k_rms,
        k_min,
        k_max,
        mismatch,
        c,
        grad_h_rms,
        residual_flux,
    )


def casimir_lower_bound(windings, lengths_max, shear_max):
    """Lower bound D(phi) using the retained positive windings.

    Upper bound each squared length over the whole cylinder, including
    the fibre shear. Its inverse eleventh power is then a lower bound.
    Dropping all further positive terms preserves the inequality.
    """
    U, V, F, W, Z = lengths_max[2:]
    u, v, t_shifted, s, z = windings  # t_shifted = j_t - 5 j_s/6
    fibre_max = F * abs(t_shifted) + shear_max * W * abs(s)
    length_squared_max = (
        (U * u) ** 2 + (V * v) ** 2 + (W * s) ** 2 + (Z * z) ** 2 + fibre_max**2
    )
    return 16 * CASIMIR * np.sum(length_squared_max ** (-5.5))


def wall_remainder(profile, z_max):
    """Return bounds for the two relative corrections to the mean wall energy.

    On the wall write H = <K_*> at fixed x and M = <K_*> over the
    whole wall. These are K_{wall,x} and Kbar_wall in Sec. 3.1.
    The fit F_* = F_0 H/M gives E_wall/E_wall,0 = <H^2/K_*>/M^2.
    Since <H-K_*> = 0, this equals 1/M + <(H-K_*)^2/K_*>/M^2.
    """
    # Only pure z modes of h contribute to M-1. The correction delta K
    # has zero mean in x. For a normalized nonnegative source the
    # Poisson coefficients are bounded by c/p_z^2. The half-period
    # source grid has p_z = 4 pi n/Z, so sum_{n != 0} 1/p_z^2 = Z^2/48.
    inverse_momentum_sum = z_max**2 / 48
    mean_shift = profile.source_density * inverse_momentum_sum
    mean_min = 1 - mean_shift
    if mean_min <= 0 or profile.k_min <= 0:
        raise ValueError("The wall square requires positive K and wall mean.")

    # K-H retains only modes varying in y,u,v. The z-average of those
    # modes has rms <= ||h-h_x||. For the z-dependent part, evaluating
    # the Fourier series at the wall can add modes coherently. At each
    # tangential momentum apply Cauchy-Schwarz with weights 1/p_z,
    # then Parseval along the wall. This bounds its rms by
    # sqrt(sum 1/p_z^2) ||d_z h||. The pure-x delta K cancels from K-H.
    wall_mismatch = profile.non_x_rms + sqrt(inverse_momentum_sum) * profile.grad_h_rms
    normalization = mean_shift / mean_min  # |1/M - 1|
    square = wall_mismatch**2 / (profile.k_min * mean_min**2)
    return normalization, square


def transfer_bounds(axes, ref, worst, p0_max, wall_max, d_min):
    """Replace the radius-16 source by any source in the tested class at fixed
    fitted fibre flux, circle curvatures, and wall field. Change K and Y
    together so that Bianchi and Y=-*dK continue to hold. The Bianchi
    feedback from the fixed flux and curvature stays fixed, and its peak
    bound uses the same pure-x Fourier envelope for every normalized source.
    Thus the lower K bound for the worst cap still holds.

    Proof of the L1 estimate. A positive radial density is a mixture of
    shells. The potential of a shell of radius s on the flat transverse
    cover is -pi/max(s,r)^3, in Planck units. For s >= t the shell potential
    difference is nonnegative, supported on r <= s, and has integral
    q*(s^2-t^2)/10. For example, integrate Delta(r^2)=10 by parts against
    the compactly supported difference and use Poisson's equation.
    Two mixtures of shells supported within R=16 have L1 difference at most
    q*R^2/10 per plane by integrating over pairs of shells. Periodize, divide
    by volume, and subtract the constant mean to maintain <K>=1. This at
    most doubles the L1 bound. At the wall only the constant shift survives.
    Here c = n_planes*q/Vol_5 on the cover. No point source is inserted
    into an inverse K or into the energy anywhere in this comparison.
    """
    _, c, _, hx, _, _ = geometry_bounds(axes)
    one = c * 16**2 / 10
    # Absolute sum of Fourier coefficients of fitted pure-x h is <= hx.
    # Weight difference at fixed numerator is |delta K|/(K_ref*K_new).
    bulk_num = (p0_max**2 / 4) * (1 + hx) ** 2 * 2 * one
    # F_ref/F0 = x-dependent wall average of K_ref divided by its wall mean.
    # At wall only the constant shift survives, even for the smaller balls.
    wall = (
        wall_max * (ref.k_max / ref.k_min) ** 2 * one / (ref.k_min * (ref.k_min - one))
    )
    print(f"Fixed-fit transfer, <|delta K|> <= {2 * one:.9g}, wall <= {one:.9g}")
    ppm = 1e6 / d_min
    bulk = bulk_num / (ref.k_min * worst.k_min)
    print(
        f"Absolute energy change in ppm, bulk <= {bulk * ppm:.9g}, "
        f"wall <= {wall * ppm:.9g}, sum <= {(bulk + wall) * ppm:.9g}"
    )
    assert (bulk + wall) * ppm < 0.000029

    # For smaller radii, use the exact isolated central potential instead
    # of the loose heat bound. Removing the radius-16 self-potential can
    # only raise K before mean subtraction. At most one ball covers a point.
    # For density proportional to (1-x^2)^m, x=r/R, the greatest depth
    # of the new isolated potential is pi/R^3 times the ratio of moments
    # integral x*(1-x^2)^m dx / integral x^4*(1-x^2)^m dx, from 0 to 1.
    print(
        "Formal small-ball stress tests at fixed fit, in the regulated classical model only"
    )
    for radius, name, moment in [
        (2.0, "uniform", 5 / 2),
        (2.5, "parabolic", 35 / 8),
        (3.0, "quartic", 105 / 16),
    ]:
        k_low = ref.k_min - pi * moment / radius**3 - one
        assert k_low > 0
        change = (bulk_num / (ref.k_min * k_low) + wall) * ppm
        print(
            f"R={radius:g} {name}, K_min >= {k_low:.8g}, |change| <= {change:.9g} ppm"
        )
        assert change < 0.004


def run():
    winds = winding_list()
    assert winds.shape == (5, 29765)
    axes = neighborhood_axes(winds)
    ends = np.outer(SOFT_RANGE, axes[:, 0])
    width = HARD_RADIUS * np.linalg.norm(axes[:, 1:], axis=1)
    lower, upper = ends.min(axis=0) - width, ends.max(axis=0) + width
    lengths_min = L0 * np.exp(lower[:7])
    lengths_max = L0 * np.exp(upper[:7])
    shears = np.maximum(abs(D0 + lower[7:]), abs(D0 + upper[7:]))
    d_min = casimir_lower_bound(winds, lengths_max, shears[2])
    assert np.isclose(d_min, 1.30339187e-17, rtol=1e-6, atol=0)
    X, Y, U, _, _, _, Z = lengths_min
    # Triangular transverse shear has singular values >= 1-||shear||.
    safe_min_separation = min(lengths_min[[0, 1, 2, 3, 6]]) * (1 - sum(shears[:2])) / 2
    assert safe_min_separation > 2 * 16
    assert Z / 4 > 16  # no source support reaches the wall
    wall_max = 2 * Q / Z * (1 / (3 * (X * U) ** 2) + (4 * WILSON_MAX / (X * Y)) ** 2)
    print("One-sided numerical bounds over the full trial cylinder")
    print(
        " R    peak/avg    K_min     bulk_ppm     wall_ppm    total_ppm    |slope|     quadratic"
    )
    for R in (16.0, 12.0, 7.0):
        for b in (1.0, 7 / 2, 63 / 8):
            profile = profile_bounds(axes, R, b)
            assert 0 < profile.k_min < 1 < profile.k_max
            p0_max = profile.mean_flux_over_gap * (2 * pi / X)
            bulk = (p0_max * profile.mismatch) ** 2 / (4 * profile.k_min)
            wall = wall_max * sum(wall_remainder(profile, lengths_max[6]))
            ppm = 1e6 / d_min
            slope = profile.mismatch / (2 * profile.k_min)
            stiffness = 1 / (4 * profile.k_max)
            if R == 16 and b == 1:
                ref = profile
                assert np.isclose(bulk * ppm, 0.00341553567, rtol=1e-6)
                assert np.isclose(wall * ppm, 0.00181074755, rtol=1e-6)
                assert np.isclose(profile.k_min, 0.9872819108, rtol=1e-6)
            total = (bulk + wall) * ppm
            assert np.isfinite(total) and total < 0.063
            print(
                f"{R:2.0f}  {b:9.3f}  {profile.k_min:.6f}  {bulk * ppm:.8f}  {wall * ppm:.8f}  "
                f"{total:.8f}   {slope:.3e}   {stiffness:.7f}"
            )
    print(
        "The last row covers the whole class with peak/average <= 63/8 and 7 <= R <= 16."
    )
    transfer_bounds(axes, ref, profile, p0_max, wall_max, d_min)


if __name__ == "__main__":
    run()
