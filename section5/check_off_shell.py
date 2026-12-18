"""Off-shell ingredients and sensitivity. See Offshell.md for scope and units."""
from itertools import combinations
from math import comb, gamma, hypot, prod, sqrt, ceil
from pathlib import Path
import csv
import numpy as np
from scipy.optimize import brentq
from force_and_stiffness_inputs import ROWS, LONG_SHORT, TOTAL, CROSS
from check_stiffness import BULK, WARP, WALL, MIX
from check_extra_modes import (
    TABLE_ALLOWANCE_PPM, JOINT, MOTION_RANGE, SHORT_FLOOR, original_floors,
    joint_floor, added_force_speed, stress_check,
)
from check_minimum import images, L_REF
from check_finite_well import WELL_PPM


def polarizations():
    d = 10
    yy = [d*(d-1)/4, -3*(d-1)/4, 1/4, -16]
    assert sum(yy) == 0
    print("Periodic wall contact, vector, ghost and spin weights:", yy)
    for n, c in ((1,-10),(4,2),(5,6)):
        s = [-1]*n + [1]*(11-n)
        for i,j in combinations(range(11),2):
            a,b = s[i],s[j]
            rest = [v for k,v in enumerate(s) if k not in (i,j)]
            e2 = sum(x*y for x,y in combinations(rest,2))
            trace = 2+2*a*b+2*(a+b)+prod(s)*(a+b)*(e2-2*sum(rest)+3)
            assert trace == c*(a+b)//2
        print(f"Bulk curvature trace for {n} flips: {c}, tested on 55 sections")


def orbital():
    xi = sqrt(2.39e-6)
    v = np.linspace(0,1,100001)
    b,e,z = 2.5-5.5*v,np.sqrt(v*(1-v)),np.hypot(v,1-v)
    B,S,j = xi*np.array([sqrt(2),2.070,2.033])
    L = 11*B*z + 11*e*S + abs(b)*j
    a = abs(b)*L+11*sqrt(2)*e**2*B+(5.5*e**2+abs(b))*j+11*v*e*S
    J = np.hypot(a,2*xi*b).max()
    Q = (L**2/2+3*xi**2+1.25*j**2+2.75*(2*z*B+2*e*S+v*j)**2
         +5.5*(2*B**2+v*S**2+4*e*S*B+2*v*B*j)).max()
    print(f"Orbital sampled mixed coefficient {J:.7f}, force {1000*.00376*J:.6f}, quadratic {Q:.7f}")
    assert J<.13 and Q<.0014
    for cutoff in (950,1900):
        ds = L_REF[2:,None]*images(cutoff)
        a = (ds**2).sum(axis=0)/4
        w = a**(-5.5)
        for e in (1,1.15):
            h = 10*np.average(a,weights=w)*sum(
                comb(3,r)*e**(4.5+r)*gamma(4.5+r)/gamma(5.5) for r in range(4))
            print(f"Cut {cutoff}, broadening {e:g}, two-gradient moment {h:.6g}, "
                  f"example at 2.6e-7: {1e6*h*(2.6e-7)**2:.4f} ppm")


def comparison(f=1, height=1.34, amplitude=1.80, visits=0, extra=None):
    """Keep all other inputs fixed. Scale the four higher-loop slopes and
    six LL/LH costs only. Keep both larger unrounded wall forces."""
    k = "Higher loops"
    y = np.array(ROWS[k])
    y[0] = 0
    y[[2,4]] += [.001,.003]
    t = np.array(TOTAL)
    t[3] += visits
    t[[2,4]] += [.001,.003]
    cross = np.array(CROSS)
    if extra is not None:
        t += extra[:8]
        cross += extra[8:]
    value,j,a,h,d,b,w,m = t + (f-1)*y
    bb,aa,ba = cross+(f-1)*np.array(LONG_SHORT[k])
    P,R,A,M = BULK-b,WARP-b,WALL-w,MIX+m
    H = np.array([[.120+bb,.0044+ba],[.0153+ba,.059+aa]])
    v = np.linalg.norm(H,axis=1)
    lam = amplitude/.83
    Q = np.array([[P,-M],[-M,A]])-lam*np.outer(v,v)
    gap = np.linalg.eigvalsh(Q)[0]
    original = min(original_floors(P,R,A,M,H))
    j,a,h,d = j+.20,a+.07,h+.20,d+.07
    j += 2*H[0] @ [7,.85]
    a += 2*(MIX*6.70+.0153*7+.059*.85)
    sizes = [(j/2+M*1.60)/min(P,R), a/(2*WALL),
             height*(h/2+.174*6.70+.028*1.60+MIX*.85)/.90,
             height*(d/2+.0035*6.70+.037*1.60+MIX*7)/.845]
    frac = np.array(sizes)/[6.70,1.60,7,.85]
    long = max(j*j/(4*P)+a*a/(4*WALL), j*j/(4*R))
    short = lam*(h*h+d*d)/4
    total = ceil(.30+value+ceil(long)+ceil(short*100)/100+TABLE_ALLOWANCE_PPM)
    return gap, original, R-lam*v[0]**2, frac, total


def sensitivity():
    print("Higher-loop wall slopes .491, .163 and one-loop short wall .200.")
    print("Original averaged couplings .0035, .037. Box fractions precede added-mode motion.")
    g,o,r,x,c = comparison()
    print(f"Restricted-pairing long coefficient {g:.6f}, warp {r:.6f}, total {c} ppm")
    print("Fractions of allowed displacement (long bulk, wall, short bulk, wall)",
          " ".join("%.6f"%z for z in x))
    assert g>.47 and joint_floor(o)>JOINT and r>0 and max(x)<1 and c==279
    print(f"Height alone reaches the short box at {1.34/max(x[2:]):.6f}")
    print(f"Hold the independent {SHORT_FLOOR} short floor, added sector, force and L,B,H fixed.")
    print("Individual thresholds for restricted pairings and higher-loop derivatives")
    for key,start in [('amplitude',1.80),('f',1)]:
        for name,func in [('printed .47',lambda a:a[0]-.47),
                          ('joint .030',lambda a:joint_floor(a[1])-JOINT),
                          ('added-force motion',lambda a:MOTION_RANGE-added_force_speed(a[1])),
                          ('box',lambda a:1-max(a[3]))]:
            fun = lambda z:func(comparison(**{key:z}))
            if fun(4)<0:
                print(f"  {key}, {name}: {brentq(fun,start,4):.6f}")

    g,o,r,x,c = comparison(1.50)
    print(f"1.50 times those derivatives: long coefficient {g:.6f}, "
          f"largest box fraction {max(x):.6f}, total {c}")
    assert g>0 and r>0 and max(x)<1 and c<WELL_PPM
    stress_check(o)
    g,o,r,x,c = comparison(visits=.04)
    print(f"Extra .04 in bulk short slope: box fraction {max(x):.6f}, total {c}")
    assert g>.47 and joint_floor(o)>JOINT and r>0 and max(x)<1 and c<WELL_PPM
    # All 88 inputs agree with the table. This tests transcription only.
    with Path(__file__).with_name("EFT-inputs.csv").open() as file:
        reader=csv.reader(file)
        next(reader)
        entries=list(reader)
    assert len(entries)==len(ROWS) and {x[0] for x in entries}==set(ROWS)
    for name,*values in entries:
        assert tuple(map(float,values))==(*ROWS[name],*LONG_SHORT[name])



def all_means():
    import check_finite_well as well
    winds = images(1900/.998)
    origin, axes, _ = well.reference_basis(winds)
    width = well.T_RADIUS*np.linalg.norm(axes[:,1:],axis=1)
    ends = np.outer(well.C_ENDS,axes[:,0])
    lo,hi = ends.min(axis=0)-width, ends.max(axis=0)+width
    shear = max(abs(origin[9]+lo[9]),abs(origin[9]+hi[9]))
    # Ratio of squared norms under a 2D shear: exp(+/-2 asinh(|s|/2)).
    q = np.exp(2*np.arcsinh(shear/2))
    def norm2(z):
        return ((L_REF[2:,None]*np.exp(z[2:7,None])*winds)**2).sum(axis=0)
    x,y = norm2(lo)/q,norm2(hi)*q
    m = well.SHORT_MIN
    assert np.all(L_REF[2:]*np.exp(lo[2:7])>=m)
    R = 1900/.998/sqrt(q)
    coeff = np.polynomial.polynomial.polyfromroots(-m/2)*np.prod(2/m)
    tail = 9*sum(c*R**(k-9)/(9-k) for k,c in enumerate(coeff))
    def excess(T):
        z = np.clip(11*T/9,x,y)
        return 16*np.sum((z-T)*z**(-5.5))+tail
    T = brentq(excess,1,1e6)
    for e in (1,1.18):
        h = 10*T/4*sum(comb(3,r)*e**(4.5+r)*gamma(4.5+r)/gamma(5.5)
                       for r in range(4))
        print(f"Five-axis thermal sum over the well, width {e:g}, "
              f"moment <= {h:.6g}, example {1e6*h*(2.6e-7)**2:.4f} ppm")
        assert h < (6.04e6 if e==1 else 1.96e7)



def separated():
    # A local frozen bulk orbital example with two independent strains.
    # Choose three image endpoints 0, the shortest thermal winding, and
    # one integer translation along u. Use their pairwise differences.
    X = (L_REF[2:,None]*images(950)).T
    d = X[np.argmin(np.sum(X**2,axis=1))]
    w = np.array([L_REF[2],0,0,0,0])
    points = np.stack([d,w,d-w])
    time = (d@d)/22
    weights = np.array([3,2,1])/(4*11*time)
    a = np.array([1,-1,0,0,0])
    b = np.array([0,-1,0,0,1])
    z = weights @ points**2
    def relative(x,y):
        return np.exp(-z @ np.expm1(2*(x*a+y*b)))
    mixed = 4*((z@a)*(z@b)-z@(a*b))
    for eps in [1e-4,5e-5]:
        test = sum(i*j*relative(i*eps,j*eps)
                   for i in (-1,1) for j in (-1,1))/(4*eps**2)
        assert abs(test-mixed)<2e-5*max(1,abs(mixed))
    print(f"Frozen three-line orbital, mixed derivative / value {mixed:.6f}")


if __name__=="__main__":
    print("[Calculated here] Polarization identities, scalar orbital examples and conditional sensitivity")
    polarizations()
    orbital()
    all_means()
    separated()
    sensitivity()
    print("[Estimated by EFT] Full loop derivatives, core response and collective short-wave gains")

