"""How many waves can add coherently on one OM5? Appendix C, tidal example.
Charge and tension fix the monopole. No microscopic density is used.
"""

from itertools import product
from math import pi, ceil
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_warp_overlap as geometry


def count_density(E):
    """Upper count per cell volume in the worst parity class."""
    axes = geometry.neighborhood_axes(geometry.winding_list())
    lo, hi = np.array(
        [
            geometry.L0[i] * np.exp(geometry.offsets(axes, np.eye(10)[i]))
            for i in (0, 1, 2, 3, 6)
        ]
    ).T
    # Half-period grid: one parity class has reciprocal pitches 4 pi/L.
    # Sum u,v,z explicitly. Their momenta shift x,y through the shears.
    # At remaining radius R the x count is <=1+X sqrt(R^2-p_y^2)/(2pi).
    # Sum this over y with peak + integral/pitch, valid for any shift.
    # Divide by XY/4, then by the minimum short cell volume.
    X, Y = lo[:2]
    bound = 0.0
    cutoff = ceil(E * max(hi[2:]) / (4 * pi) + 0.5)
    lattice = np.array(list(product(range(-cutoff, cutoff + 1), repeat=3)))
    for phase in product((0, 0.5), repeat=3):
        p = (lattice + phase) * 4 * pi / hi[2:]
        remain = E**2 - (p * p).sum(axis=1)
        R = np.sqrt(remain[remain >= 0])
        area = R**2 / (4 * pi) + 2 * R / pi * (1 / X + 1 / Y) + 4 / (X * Y)
        bound = max(bound, area.sum() / np.prod(lo[2:] / 2))
    return bound


INCIDENT_TIDE = 8e-7


def regular_image_tide(lower, upper, density, split, panels_per_decade):
    """Frobenius-norm estimate on the regular Poisson Hessian at an OM5."""
    widen = 1.30
    def kernel(t):
        return (geometry.Q / (4*pi*t)**2.5 / t
                * (np.sqrt(5)/2 + 1/(np.e*(1-1/widen))))

    def images(t):
        # Omit the central image. Repeat each source at half a period.
        return np.expm1(sum(geometry.log_theta(16*pi/L, 1/(widen*t)) for L in lower))

    start = 0.5
    # For each noncentral image, t^(-7/2) exp(-r^2/(4*widen*t))
    # increases up to at least start. Its endpoint bounds this first interval.
    assert (min(lower)/4)**2 / widen > 3.5*start
    edges = np.geomspace(start, split, 1 + ceil(panels_per_decade*np.log10(split/start)))
    near = start*kernel(start)*images(start)
    near += np.dot(np.diff(edges), kernel(edges[:-1])*images(edges[1:]))
    far = density*np.expm1(sum(geometry.log_theta(L, split) for L in upper))
    self_tail = geometry.Q / (4*pi*split)**2.5 / np.sqrt(5)
    return near + far + self_tail


def matched_field_examples():
    import check_flux_square as profiles

    axes = geometry.neighborhood_axes(geometry.winding_list())
    lower = [geometry.L0[i]*np.exp(geometry.offsets(axes, np.eye(10)[i])[0])
             for i in (0, 1, 2, 3, 6)]
    upper, density, _, axial, _, _ = geometry.geometry_bounds(axes)
    estimates = [regular_image_tide(lower, upper, density, split, n)
                 for split in (2400, 3000, 3600) for n in (1100, 2200)]
    assert all(0 < value < INCIDENT_TIDE for value in estimates)
    print("Regular image tide, range over heat splits and resolutions:",
          f"{min(estimates):.5g}", f"{max(estimates):.5g}", "use", INCIDENT_TIDE)

    correction = np.sqrt(5)*profiles.profile_bounds(axes).delta_k_rms
    mean_shift = density*upper[-1]**2/48
    assert 0 < mean_shift < 1
    fraction = 1 - (axial + correction)/(1 - mean_shift)
    assert .99 < fraction <= 1
    print("Matched magnetic fraction, mean-frame lower bound:",
          np.floor(fraction*1e6)/1e6)


def run():
    # HW reflection phase after absorbing the linear term into Z.
    # Leading reflection terms for metric and form. Estimate
    # each in absolute value without using their leading cancellation.
    E = 0.12
    wall_weight, h3, h7 = 4 / 187, pi / 4, 0.50 ** (-7)
    curvature_rms, D_min = 1.5e-10, 1.479e-17
    value = 1.0e6 * wall_weight * h3 * curvature_rms**2 / (4 * D_min)
    quadratic = wall_weight * 7 * (6**2 + 2 * 4**2) / 8 * (h3 * E**2 + h7 * E**6)
    print(
        f"HW leading energy estimate per invariant {value:.3f} ppm; quadratic loss {quadratic:.5f}"
    )
    assert 2 * value < 25 and quadratic < 0.035
    print("These test the principal terms only, using phase and curvature inputs.")

    count = count_density(E)
    used = 3.12e-8
    print(f"Geometric estimate for mode count / cell volume: {count:.4g} < {used:g}")
    assert count < used

    # EFT estimates, in Planck and tension units. Flux and curvature
    # coefficients 10,24. Field/gradient conversion 5; amplification
    # factors 4,9 on each leg for exposure to shorter waves.
    def loss(flux, tide):
        return geometry.Q / 2 * used * 5**2 * (10 * flux**2 + 24 * E**2 * tide**2)

    print(
        "Estimated OM5 quadratic losses before/after short-wave response:",
        loss(1, 1),
        loss(4, 9),
        "use .026",
    )
    assert loss(4, 9) < 0.026
    print("This tests the stiffness estimate, not the 4 ppm starting energy.")
    matched_field_examples()


if __name__ == "__main__":
    run()
