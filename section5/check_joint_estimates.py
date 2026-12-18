"""Nominal comparison and the joint 10% sensitivity test in Assumptions.md.
Keep the rounded comparison. Also use the unrounded higher-loop slopes
and test a larger short-wall one-loop slope on the long ray.
"""
from check_finite_well import WELL_PPM
from math import ceil, hypot
import numpy as np
from check_motion import losses
from check_stiffness import BULK, WARP, WALL, MIX
from check_extra_modes import joint_floor, MOTION_RANGE, TABLE_ALLOWANCE_PPM, original_floors, stress_check
from force_and_stiffness_inputs import TOTAL, CROSS, ROWS


def short_wall_column():
    # Zero short displacement. Each change term of positive degree k in
    # the classical majorant averages to 1/(k+1) <= 1/2 on the long ray.
    col = losses(.00670,.00160,.10)[:,2]
    np.testing.assert_allclose(col, losses(.00670,.00160,.05)[:,2], rtol=1e-7, atol=1e-9)
    b,p,a = np.array([.001,.001,.014]) + col/2
    print(f"Short-wall force only, averaged classical column {hypot(b,p):.9f}, {a:.9f}")
    assert hypot(b,p)<.0020 and a<.0212
    return .0020,.0212


def evaluate(scale, displacement, propagation, wall_loop=None, column=(.0035,.037),
             *, estimates=TOTAL, required_joint_floor=0):
    inputs = np.array(estimates)
    if wall_loop is not None:
        inputs[2] += .491 - ROWS["Higher loops"].long_wall_force
        inputs[4] += .163 - ROWS["Higher loops"].short_wall_force
        inputs[4] += wall_loop - ROWS["Wall one loop"].short_wall_force
        assert abs(inputs[2]-1.166)<1e-12 and abs(inputs[4]-(.332+wall_loop))<1e-12
        print(f"Unrounded higher-loop slopes, wall one-loop cap {wall_loop:.3f}, column {column}")
    value,j,a,h,d,b,w,m = inputs*scale
    bb,aa,ba = np.array(CROSS)*scale
    lam = propagation/.83
    P,R,A,M = BULK-b, WARP-b, WALL-w, MIX+m
    coupling = np.array([[.120+bb,.0044+ba],[.0153+ba,.059+aa]])
    arms = np.linalg.norm(coupling,axis=1)
    lower = np.linalg.eigvalsh([[P,-M],[-M,A]]-lam*np.outer(arms,arms))[0]
    warp = R-lam*arms[0]**2
    radius = np.array([6.70,1.60,7.,.85])
    x,r,u,s = radius
    j += .20+2*coupling[0] @ [u,s]
    a += .07+2*(MIX*x+.0153*u+.059*s)
    h += .20
    d += .07
    # Scale the source additions to the classical averaged coupling too.
    sizes = np.array([(j/2+M*r)/min(P,R), a/(2*WALL),
        displacement*(h/2+(.100+scale*.074)*x+(.014+scale*.014)*r+MIX*s)/.90,
        displacement*(d/2+column[0]*x+column[1]*r+MIX*u)/.845])
    response = lam*(h*h+d*d)/4
    # Recheck motion with original costs varied and the independent estimates fixed.
    direct = .30+value+response+TABLE_ALLOWANCE_PPM
    down, up = j*j/(4*P)+a*a/(4*WALL), j*j/(4*R)
    print(f"Table factor {scale:.2f}, height {displacement:.2f}, propagation {propagation:.2f}")
    print("Long bulk, wall, short bulk, wall:", " ".join(f"{k:.5f}" for k in sizes))
    print(f"Long coefficient {lower:.6f}, warp magnitude {warp:.6f}")
    print(f"Direct {direct:.4f}, fall {down:.4f}, rise {up:.4f} ppm")
    print(f"Rounding direct and larger excursion upward gives {ceil(direct)+ceil(max(down,up))} ppm")
    assert lower>0 and warp>0 and np.all(sizes<radius)
    original = min(original_floors(P,R,A,M,coupling))
    stress_check(original)
    assert joint_floor(original) > required_joint_floor
    if wall_loop is not None:
        reserve = MOTION_RANGE/1000
        print(f"Short energy {response:.6f} ppm. Short wall including {reserve:.3f}: "
              f"{sizes[3]+reserve:.6f}")
        assert np.all(sizes+reserve<radius)
        if wall_loop == .280 and scale == 1.10:
            assert np.all(sizes[:2]+reserve < [6.41,1.12])
            inner = displacement*(d/2+column[0]*6.41+column[1]*1.12+MIX*u)/.845
            print(f"Short wall on smaller long box including reserve: {inner+reserve:.6f}")
            assert inner+reserve<.83
        total = ceil(.30+value+ceil(100*response)/100+TABLE_ALLOWANCE_PPM)+ceil(max(down,up))
        assert total == ceil(direct)+ceil(max(down,up))
    return sizes,lower,direct,max(down,up)


# Slope and long-long cost estimates discussed in Physical.md.
DERIVATIVE_TEST = {
    "Local HW terms": ("mixing_cost",),
    "OM5 tidal response": ("long_wall_force", "short_wall_force", "wall_cost", "mixing_cost"),
    "Bulk one loop": ("long_wall_force", "short_wall_force", "wall_cost", "mixing_cost"),
    "Local and threshold terms": (
        "long_bulk_force", "long_wall_force", "short_wall_force", "wall_cost", "mixing_cost"
    ),
    "Long-wavelength loops": (
        "long_bulk_force", "short_bulk_force", "short_wall_force", "bulk_cost", "mixing_cost"
    ),
}


def test_derivative_allowances(factor, required_joint_floor=0):
    """Vary these derivatives simultaneously, holding all other inputs fixed."""
    changes = TOTAL._asdict()
    for key, fields in DERIVATIVE_TEST.items():
        for field in fields:
            changes[field] += (factor - 1) * getattr(ROWS[key], field)
    print(f"Selected Table 4 derivative allowances multiplied by {factor:g}")
    sizes, _, direct, fall = evaluate(1, 1.34, 1.80,
        estimates=TOTAL._replace(**changes), required_joint_floor=required_joint_floor
    )
    reserve = MOTION_RANGE / 1000
    assert np.all(sizes + reserve < [6.70, 1.60, 7., .85])
    return ceil(direct) + ceil(fall)


if __name__=='__main__':
    print("[Calculated here] Joint sensitivity of the original fibre-independent profile sector")
    print("Rounded table, original averaged couplings")
    x,g,d,l = evaluate(1,1.34,1.80)
    assert x[1]<1.03
    assert g>.47 and ceil(d)+ceil(l)==279
    x,g,d,l = evaluate(1.10,1.36,1.98)
    assert x[1]<1.10
    assert np.allclose(x,[6.38,1.10,6.91,.82],atol=.015,rtol=0)
    assert abs(g-.39)<.01 and abs(d-281)<1 and abs(l-32)<1
    column = short_wall_column()
    for q,c in ((.200,(.0035,.037)), (.200,column), (.280,column)):
        for scale,height,prop in ((1,1.34,1.80), (1.10,1.36,1.98)):
            x,g,d,l = evaluate(scale,height,prop,q,c)
            assert x[1] < (1.03 if scale == 1 else 1.10)
            expected = 279 if scale == 1 else (313 if q == .200 else 314)
            assert ceil(d)+ceil(l)==expected
    print("The test holds the uniform .28 short floor, added sector, forces and L,B,H fixed.")
    assert test_derivative_allowances(1.5, required_joint_floor=.03069) == 281 < WELL_PPM
