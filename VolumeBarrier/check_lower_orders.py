"""Regenerate the lower-order comparison in section 5.6. See LowerOrders.md.

Python 3 with NumPy and SciPy. No files are changed. By default, evaluate
the wall quadrature anew. --saved reads its endpoint integrals instead.
Both modes solve the stationary equations and compute the winding sums.
"""
import argparse
import csv
import math
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT / "survey"), str(ROOT)]
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
import paired
import repeats
from model import D
from response import geom, get, hess, ref, spectral, stationary, wind


def check(x, expected, tol=2e-4):
    if not np.all(np.isfinite(x)) or not np.allclose(x, expected, rtol=tol, atol=0):
        raise ValueError(f"Computed {x}, expected {expected} within relative tolerance {tol}")


def direct(m, s, barrier, saved):
    # Each output is a 2 x 3 x 3 array (endpoint, j, metric/flux/sum).
    with (ROOT / "survey" / "paired-2200-12.csv").open() as src:
        by_name = {r["term"]: r for r in csv.DictReader(src)}
    stored = np.array([[[float(by_name[f"{d} {term}"][col])
                         for term in ("metric", "flux", "paired")] for d in (4, 6, 8)]
                       for col in ("Umin/B", "Usaddle/B")])
    if saved:
        result = stored
    else:
        result = np.array([paired.data(y, 12) / barrier for y in (m, s)])
        check(result, stored, 3e-5)
    check(result[:, :, 0] + result[:, :, 1], result[:, :, 2], 3e-5)
    return result


def heat_insertion(y, cut, j):
    """Apply (-Delta_parallel)^(2+j) to the free 10-tangent-dimensional heat kernel.

    In units ell_11=M_UV=1. With n=2+j, the polynomial is L_n^4(f*x)
    and x=L^2/(4*tau). Integrating each power of x gives the gamma below.
    The lattice weights include the 256 states and the free determinant's 1/2.
    """
    (_, _, U, V, F, W, Z), (_, _, dw), unit = geom(y)
    u, v, t, w, z, mult = wind(cut)
    b2 = (U*u)**2 + (V*v)**2 + (F*t+dw*W*w)**2 + (W*w)**2
    L2 = b2 + (Z*z)**2
    n = 2+j
    coeff = [(-1)**r * math.comb(n+4, n-r) * math.gamma(4.5+n+r) / math.factorial(r)
             for r in range(n+1)]
    integral = np.polynomial.polynomial.polyval(b2/L2, coeff)
    ratio = math.factorial(n) * 4**n * integral / (2*math.gamma(5.5)*L2**(n-1))
    return unit * (8/Z) * np.sum(mult * L2**(-5.5) * ratio)


def cubic(m, s, barrier, cut, w):
    # delta(y,cut,r,j) includes the Taylor weights of r cubic and j seventh
    # order insertions. At M_UV*ell_11=1, h3 = -2*c_0^wall = pi/4.
    # The seventh-order phase coefficient is -2*c_w, with c_w = c_2^wall.
    delta = repeats.delta
    first = (delta(s, cut, 1, 0) - delta(m, cut, 1, 0)) / barrier
    check(first, -math.pi*w[0]/8, 1e-9)
    print(f"Matched cubic phase, one insertion: {first:+.10e} of B0")

    def extra(y):
        return sum(delta(y, cut, r, 0) for r in (1, 2, 3))

    def potential(y):
        v, g = get(y, {}, 1, cut)
        return v + extra(y), g + repeats.grad(extra, y)

    mm, ss = [stationary(potential, y) for y in (m, s)]
    for y, neg in ((mm, 0), (ss, 1)):
        eig = np.linalg.eigvalsh(hess(potential, y))
        if np.min(abs(eig)) < 1e-8 or np.count_nonzero(eig < 0) != neg:
            raise ValueError("Unexpected Hessian signature in the ten length and shear variables")
    finite = (potential(ss)[0] - potential(mm)[0])/barrier - 1
    check(finite, -0.01475023783, 2e-7)
    print(f"Through three cubic insertions, extrema re-solved: {100*finite:+.7f}% of B0")

    def linear(y):
        return delta(y, cut, 0, 1) + delta(y, cut, 1, 1)

    shifted = (linear(ss) - linear(mm))/barrier
    check(shifted, -3.63392942e-7, 2e-7)
    print("Seventh-order winding slope per c_w, normalized by original B0")
    print("The second column of slopes uses the shifted extrema and the mixed insertion.")
    for scale in (1., .5):
        print(f"M_UV*ell_11={scale:.2f}   without cubic {w[2]/scale**7:+.8e}   with cubic {shifted/scale**7:+.8e}")


def estimates(m, barrier, cut):
    # Use the same lengths, units and reference potential as the full calculation.
    (X,Y,U,V,F,W,Z), (_,_,dw), _ = geom(m)
    a = 4*F/(X*Y)
    H = 8*(2*math.pi)**3/(U*V*F*Z)
    u,v,t,w,z,_ = wind(cut)
    L = np.sqrt(((U*u)**2+(V*v)**2+(F*t+dw*W*w)**2+(W*w)**2+(Z*z)**2).min())
    k = 2*math.pi/L
    ratio = abs(spectral(m,cut)[0])/barrier
    print("Simple estimates with ell_11=1. The energy unit in the solver is M4^2 D_ref.")
    print(f"B0/M4^2={barrier*D:.5e}, a={a:.5e}, leading normal flux={H:.5e}, Z={Z:.3f}")
    print(f"Bulk a^8 / (4 M^6) in barrier units: {a**8/(4*.75**6*barrier*D):.4e}")
    print(f"Wall H^4 / (Z M^3) in barrier units: {H**4/(Z*.50**3*barrier*D):.4e}")
    print(f"Shortest translation L={L:.3f}, 2*pi/L={k:.5f}, (k/0.50)^7={(k/.50)**7:.3e}")
    print(f"|V_Cas(m)|/B0={ratio:.2f}, rough winding correction / B0={ratio*(k/.50)**7:.3e}")
    check([barrier*D,a,H,Z,L,ratio],[2.64146e-20,3.57236e-7,3.57428e-7,196.492,186.820,976.41],.00003)


def main(saved):
    cut = 2200
    m, s, _, _, B, _, _ = ref(cut)
    print("At fixed flux, B0 is the original barrier. Negative slopes lower it.")
    estimates(m, B, cut)
    print("Wall integrals:", "using saved endpoints" if saved else "recomputing and comparing with saved endpoints", flush=True)
    endpoints = direct(m, s, B, saved)
    slopes = endpoints[1] - endpoints[0]
    waves = []
    for j in range(3):
        vals = []
        for y in (m, s):
            v = heat_insertion(y, cut, j)
            check(v, -2*(-1)**j*spectral(y, cut, 3+2*j)[0], 3e-9)
            vals.append(v/B)
        waves.append(vals[1]-vals[0])
        print(f"Q{j} energy / B0, minimum then saddle. Direct pair {endpoints[0,j,2]:+.9e}, {endpoints[1,j,2]:+.9e}. "
              f"Winding {vals[0]:+.9e}, {vals[1]:+.9e}.")
    check(waves, [3.7683e-2, 7.1137e-5, -3.66083e-7])
    check(slopes[:,0], [-2.67403946e-3, -7.78756503e-6, -5.70087215e-8])
    check(slopes[:,2], [-1.73239652e-9, 4.66798399e-11, 4.58294048e-13], 3e-5)
    print("Slopes per unit coefficient at M_UV*ell_11=1. The first two reflection coefficients are matched.")
    print(" d        curvature               flux             direct sum          winding")
    for j in range(3):
        print(f"{4+2*j:2d} " + " ".join(f"{v:+20.11e}" for v in (*slopes[j], waves[j])))
    cubic(m, s, B, cut, waves)
    # As in check_barrier.py, add *magnitudes* for the conservative plane estimate.
    with (ROOT / "survey" / "catalogue-2200-9.csv").open() as src:
        rr = next(r for r in csv.DictReader(src) if
                  (r["sector"], r["d"], r["derivatives"], r["product"]) == ("plane", "4", "0", "RR"))
    a, b = float(rr["norm_min"]), float(rr["norm_sad"])
    check(a+b, 6.09914e-10)
    print(f"OM5 curvature norm estimate at M_UV*ell_11=1: {a:.7e} + {b:.7e} = {a+b:.7e}")
    print("Lower-order checks passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--saved", action="store_true", help="use the supplied direct wall integrals")
    main(parser.parse_args().saved)
