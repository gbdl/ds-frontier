"""Supporting calculations for Additional-modes.md. Length unit ell_11.

Numerical checks of analytic inequalities and selected EFT estimates.
The aggregate estimates are specified in check_extra_modes.py.
"""

from math import pi, sqrt, exp, prod
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import quad

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_finite_well as well
import check_minimum as model
from wall_recipe import theta
from check_loop_ingredients import ir

# Outward bounds on X,Y,U,V,F,W,Z over the entire trial region.
LOW = np.array([1492000.0, 7648.0, 175.0, 115.0, 1196.0, 85.0, 187.0])
HIGH = np.array([1972000.0, 9069.0, 199.0, 132.0, 1304.0, 104.0, 209.0])
SQRT_D = 6.325e-9  # Upper bound checked in check_geometry.py.
D_MIN = 1.479e-17
WALL_TIME = 2.35e6


def gaps():
    origin, axes, _ = well.reference_basis(model.images(1900 / 0.998))
    widths = well.T_RADIUS * np.linalg.norm(axes[:, 1:], axis=1)
    ends = np.outer(axes[:, 0], well.C_ENDS)
    low, high = ends.min(axis=1) - widths, ends.max(axis=1) + widths
    assert np.all(model.L_REF * np.exp(low[:7]) >= LOW)
    assert np.all(model.L_REF * np.exp(high[:7]) <= HIGH)
    assert np.max(np.abs([origin[7:9] + low[7:9], origin[7:9] + high[7:9]])) < 0.002
    shear = max(abs(origin[9] + low[9]), abs(origin[9] + high[9]))

    # n_t >= 3 already costs 6*pi/F. Negative labels give the same bounds.
    def torus_gap(denominator):
        candidates = [2 * pi / (denominator * HIGH[5]), 6 * pi / HIGH[4]]
        for n in (1, 2):
            shift = 5 * n / 6
            distance = abs(shift - round(shift * denominator) / denominator)
            vertical = max(0, distance / HIGH[5] - shear * n / LOW[4])
            candidates.append(2 * pi * np.hypot(n / HIGH[4], vertical))
        return min(candidates)

    ordinary, thirds, root = torus_gap(1), torus_gap(3), pi / HIGH[2]
    print(
        f"Momentum lower estimates: bulk {ordinary:.6f}, wall thirds {thirds:.6f}, root {root:.6f}"
    )
    assert ordinary > 0.011 and min(thirds, root) > 0.00935


def bulk_cost(low, div, connection, flux, tension):
    """Metric and three-form half-Hessian at fixed warp. Inputs are multiplier estimates."""
    gradient = (low - sqrt(2) * connection) ** 2
    riemann = 4 * connection * (div + 1.011 / sqrt(2) + connection) + 4 * connection**2
    metric = gradient - riemann - 2 * div**2 - 8 * 0.174 * 1.1 * tension
    cross = sqrt(56 / 11) * flux
    return np.linalg.eigvalsh([[metric, -cross], [-cross, 1]])[0]


def wall_cost(gap=.00935,spin=.0008):
    """Use the high gap and the peak-plus-integral variant of the fourth-norm bound."""
    X, Y, U, V, F, _, Z = HIGH
    kx, ky, ku = 2 * pi / HIGH[:3]
    mass = 0.4 * 1.62 * gap
    low_sum = sqrt(
        mass**-4 + pi / (2 * mass**3) * (1 / kx + 1 / ky) + pi / (kx * ky * mass**2)
    )
    tail = (
        4
        * sqrt(3 * X * Y * U * V / (32 * pi**2))
        * (1 + 1.011 * sum((pi / (2 * LOW[:4])) ** 2) / ku**2)
    )
    fourth = (1 + (mass / gap) ** 2) * (low_sum + tail)
    delta_a = 0.0021 * SQRT_D * sqrt(Z / pi)
    drift = delta_a * sqrt(
        (pi / (sqrt(3) * kx * gap)) ** 2 + (9.31e7 + 2 * 6.56e6) * fourth
    )
    twist = 4 * F / (LOW[0] * LOW[1] * gap)
    distortion = 0.020
    stress = (sqrt(2) + twist + drift) * 1.05 * (0.60e-6 / gap + 2.4e-6 * sqrt(fourth))
    residual = (1 + distortion) * (
        spin + sqrt(2) * (1.15 * delta_a + 3e-12) * fourth
    ) + stress
    curl = sqrt(1 - spin - twist) - twist - drift
    assert curl > 0
    lower = (1 - distortion) * curl**2 - residual
    upper = (1 + distortion) * (sqrt(1 + spin + twist) + twist + drift) ** 2 + residual
    return lower, upper


def magnetic_overlap():
    # Schur test of multiplication by the field induced in the added sector.
    # The heat trace uses six wall directions and their largest periods.
    pitch=2*pi/HIGH[:6]
    def amplitude(t):
        return sqrt(prod(theta(t*f*f) for f in pitch))
    rms=2*14e-6*SQRT_D*sqrt(HIGH[6]/pi)
    peak=1.5e-5
    assert exp(1.5)*amplitude(3/.36**2)*rms<peak
    for gap,alpha,cap in [(3.18e-6,.30,.354),(.00935,10.,.000212),(1.e-4,1.,.00273)]:
        T=alpha/gap**2
        def integrand(logtime):
            t=exp(logtime)
            return t*exp(-t/T)*min(peak,rms*amplitude(2*t))
        value,err=quad(integrand,-12.,np.log(70*T),epsabs=1e-12,limit=160)
        cost=(1+1/alpha)*(value+err+peak*(exp(-12)+T*exp(-70)))
        print("[Calculated here] Magnetic overlap at gap",gap,cost,"use",cap)
        assert cost<cap


# EFT losses in an orthogonal splitting of the projected charged gradient norm.
# The second matrix includes subsequent neutral readjustment and mixing.
CHARGED_LOSS = np.array([[.11, .086], [.086, .20]]) + np.array(
    [[.025, .030], [.030, .040]]
)


def other_charged():
    # Half-period holonomy shifted by the Wilson amplitude, |beta|<=.35.
    gap = .00071
    assert pi*(1-2*.35)/HIGH[4] > gap
    # |q_V|<=1, |q_H|=1. Include the fitted magnetic weight.
    B=1.01*2*pi*(1/(LOW[0]*LOW[2])+4*.35/(LOW[0]*LOW[1]))
    assert B < .072*gap**2
    lo, _ = wall_cost(gap,.072)
    net = lo - np.linalg.norm(CHARGED_LOSS, 2)
    print("[Calculated here] Other charged wall families, combined wave before and after losses", lo, net)
    assert lo > .59 and net > .27


def source_multipliers():
    """Five-dimensional heat and tension estimates for one fibre harmonic."""
    lengths = LOW[[0, 1, 2, 3, 6]]
    mass = 0.011
    E = 0.121

    def heat(t):
        return (
            (4 * pi * t) ** (-2.5)
            * exp(-(mass**2) * t)
            * prod(theta(L**2 / (16 * t)) for L in lengths)
        )

    a0 = exp(170 * E**2) * heat(170)
    # Positive heat sum decreases after removing exp(-mass^2 t).
    end = 1.0e6
    integral = quad(
        lambda x: heat(exp(x)) * exp(x), np.log(95), np.log(end), epsabs=1e-14
    )[0]
    a2 = exp(95 * E**2) * (integral + heat(end) / mass**2)

    # Resolvent at all momenta on a radius-seven uniform regulator.
    # Newton kernel on the same ball plus massive kernel on all others.
    def image(r):
        return (1 + mass * r) * exp(-mass * r) / (8 * pi**2 * r**3)

    all_bands = 5 / (2 * 8 * pi**2 * 7**3)
    for n in range(1, 201):
        local = (2 * n + 1) ** 3 - (2 * n - 1) ** 3
        remote = (2 * n + 1) ** 5 - (2 * n - 1) ** 5 - local
        if n <= 6:
            # With x=y=0, u,v,z are an orthogonal rectangular sublattice.
            # Use the three distinct spacings for the nearest cells.
            from itertools import product
            for labels in product(range(-n,n+1), repeat=3):
                if max(map(abs,labels)) == n:
                    d = np.linalg.norm(np.asarray(labels)*LOW[[2,3,6]]/2)
                    all_bands += image(d-14)
        else:
            all_bands += local * image(56*n-14)
        all_bands += remote * image(max(3800,56*n)-14)
    # For n>=201 the polynomial majorant times the exponential
    # falls by a factor <0.6 per shell, even discarding r^-3.
    tail = (
        (2 * 201 + 1) ** 5
        * (1 + mass * 56 * 201)
        * exp(-mass * (56 * 201 - 14))
        / (8 * pi**2 * 0.4)
    )
    tension_all = model.Q * (all_bands + tail)
    print(f"Source heat bounds A0={a0:.7g}, A2={a2:.7g}")
    print(
        f"Regulated tension multipliers: long {model.Q * a2:.6f}, both bands {tension_all:.6f}"
    )
    assert (
        a0 < 5.8e-8 and a2 < 6.5e-6 and model.Q * a2 < 0.0017 and tension_all < 0.0239
    )


def gradient_transfer():
    """Transfer the radial Poisson solution from regulator 27 to 7.
    The Newton potential of the squared radial gradient controls its
    multiplier norm. Smooth radii and displacement corrections are inputs.
    """
    m = 0.011
    mass = (8 * pi**2 / 3) * (3 * pi) ** 2 * (1 / 7 + 1 / 3) / 7**3
    centre = 1.25 * pi**2 / 7**6

    def remote(d, r):
        # Newton shell theorem on an entire image, screening at nearest point.
        z = m * (d - r - 27)
        return mass * (1 + z) * exp(-z) / (8 * pi**2 * (d - r) ** 3)

    bound = 0.0
    for l, r in [(0, 10), (10, 27)]:
        value = centre if l == 0 else mass / (8 * pi**2 * l**3)
        for n in range(1, 201):
            count = (2 * n + 1) ** 3 - (2 * n - 1) ** 3
            remainder = (2 * n + 1) ** 5 - (2 * n - 1) ** 5 - count
            if n <= 6:
                from itertools import product
                for labels in product(range(-n,n+1), repeat=3):
                    if max(map(abs,labels)) == n:
                        d = np.linalg.norm(np.asarray(labels)*LOW[[2,3,6]]/2)
                        value += remote(d,r)
            else:
                value += count * remote(56*n,r)
            value += remainder * remote(
                max(3800, 56 * n), r
            )
        tail = (
            mass
            * 403**5
            * (1 + m * 56 * 201)
            * exp(-m * (56 * 201 - 54))
            / (8 * pi**2 * 0.4)
        )
        bound = max(bound, sqrt(value + tail))
    long = sqrt(mass * 6.5e-6)
    # Rounded multiplier estimates for the smooth background and motion.
    other = 0.0016 + 2.033 * 0.00044 + 0.00034
    print(f"Radial gradient transfer: {long:.6f} long, {bound:.6f} both bands.")
    assert long + other < 0.0082 and bound + other < 0.0137
    assert 1.205 * 0.0082 + 0.0035 < 0.014 and 1.205 * 0.0137 + 0.0035 < 0.021


    return long, bound


def classical():
    source_multipliers()
    gradient_transfer()
    long = bulk_cost(0.986, 0.041, 0.014, 0.017, 0.0017)
    all_waves = bulk_cost(0.978, 0.060, 0.021, 0.024, 0.0239)
    lower, upper = wall_cost()
    print(
        f"From multiplier estimates: bulk {long:.6f} long, {all_waves:.6f} both bands"
    )
    print(
        f"High-gap wall interval [{lower:.6f}, {upper:.6f}]; off-band <= {(upper - lower) / 2:.6f}"
    )
    assert (
        long > 0.870
        and all_waves > 0.770
        and lower > 0.915
        and (upper - lower) / 2 < 0.086
    )
    # Core multiplier and incidence factors are EFT estimates for regular fields.
    core = model.Q / 2 * 5.8e-8 * 5**2 * (12 * 5**2 + 24 * 0.12**2 * 11**2)
    print(f"Illustrative OM5 loss {core:.6f}, plus matching reserve 0.020")
    assert (
        core + 0.020 < 0.088
        and (core + 0.020) / 4 < 0.021
        and (core + 0.020) / 16 < 0.007
    )


def odd_wall(n):
    """Wall paths containing the shorter glide. Integrate positive estimates in log time."""
    from scipy.integrate import simpson

    log_times = np.linspace(np.log(1e4), np.log(WALL_TIME), n)
    out = []
    flipped = [0, 2, 4, 5]  # X, U, F, W
    kap = (2 * pi) ** 8 / 2
    weight = 4 / 187 * 248 * 20 * kap / (2 * (4 * pi) ** 5 * D_MIN)
    for time in np.exp(log_times):
        count = (4.6 * pi * time) ** 2 / prod(LOW[flipped])
        count *= theta(LOW[1] ** 2 / (4.6 * time), 0.5) * theta(
            LOW[3] ** 2 / (4.6 * time)
        )
        rms = sqrt(
            prod(
                L / sqrt(4.6 * pi * time) * theta(L**2 / (4.6 * time))
                for L in HIGH[flipped]
            )
        )
        bulk = (
            8
            * SQRT_D
            * rms
            * sqrt(23)
            * (
                (240 + 11 * 0.36 * sqrt(time)) / 0.011
                + 260 * sqrt(time)
                + 8 * 0.36 * time
            )
        )
        wall = (
            0.348
            * SQRT_D
            * rms
            * sqrt(209 / pi)
            * (37 * sqrt(time) / 0.00935 + 7 * time)
        )
        out.append(weight * count * time**-5 * np.array([1, bulk, wall]))
    return 1e6 * simpson(out, x=log_times, axis=0)


def force_checks():
    # The first entry is in energy ppm. The two slopes are in millionths of sqrt(D).
    estimates = odd_wall(513)
    np.testing.assert_allclose(estimates, odd_wall(257), rtol=1e-6, atol=0)
    print("Odd wall image: value (ppm), bulk and wall slopes (micro units)", estimates)
    assert estimates[1] < 0.011 and estimates[2] < 0.003
    exponents = np.array(
        [0.309 * 0.83 * WALL_TIME * 0.00935**2, 0.38 * 0.80 * 4e5 * 0.011**2]
    )
    print("Fibre suppression exponents at wall and bulk IR switches:", exponents)
    assert exponents[0] > 52 and exponents[1] > 14.6
    # Root 12 cannot use that suppression. Cauchy-Schwarz for a single insertion.
    marks = ir(G=3.5e-7, A=5.65e-6, E=4e-7)
    paired = marks["vector_ghost"] + marks["fermion_square"]
    measure = quad(lambda x: exp(3.32e-8 * WALL_TIME * x) / x**3, 1, 2.5e7 / WALL_TIME)[
        0
    ]
    root_force = 1e6 * sqrt(2 * paired * 1.7e-7 * measure)
    peak_force = 1e6 * sqrt(2 * paired * 3.5e-7 * measure)
    print(f"Root IR slope: {root_force:.6f}, using peak throughout {peak_force:.6f}")
    assert peak_force + 0.046 < 0.71
    # Example for nonperturbative effects. The action and prefactor are assumptions.
    prefactor = (2 * pi) ** 8 / 2 * exp(-135) * 2e12 / D_MIN
    first, second = prefactor * 8e7, prefactor * (8e7) ** 2
    print(
        f"Illustrative exp(-135) slope/sqrt(D) {first:.3g}, second variation {second:.3g}"
    )
    assert first < 1e-15 and second < 1e-7
    print(
        "These test individual scales. Joint force caps 0.23, 0.71 still use EFT judgment."
    )


def run():
    gaps()
    other_charged()
    magnetic_overlap()
    classical()
    force_checks()


if __name__ == "__main__":
    run()
