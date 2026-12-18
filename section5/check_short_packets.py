"""Representative original-sector source and loop losses. See Short-packets.md."""
from fractions import Fraction as F
from itertools import product
from math import isqrt, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))

E = F("0.36")
PI_LO, PI_HI = F("3.14159265"), F("3.14159266")
Q = 10**9
FLUX, JOINT = F("5.30"), F("1.70")


BULK_LOOP_COSTS = tuple(map(F, (".100", ".014", ".050", ".066")))

def sqrt_units(x):
    """Strict upper bound for Q sqrt(x)."""
    return isqrt(int(x * Q**2)) + 1


def conversion():
    # Each column results from setting one normalized slot equal to one.
    cols = []
    a, b = F(".1473"), F(".00255")
    for i in range(4):
        u, r, t, z = [v * (i == j) for j, v in
                      enumerate((F(sqrt_units(2), Q), F(2), F(2), F(2)))]
        y = t + F(".078")*u
        s = (r + F(".3062")*u + b*y + a*z)/(1 - a*b)
        cols.append((u, z, y, s, y + a*s))

    def entry(i, j, joint):
        u, z, y, s, h = cols[i]
        U, Z, Y, S, H = cols[j]
        A = s*S + z*Z + y*Y + a*(s*H + h*S)
        return u*U/2 + A/4 + h*H/9 if joint else A

    for joint, v, cap in [(False, (100,400,250,255), FLUX),
                          (True, (200,265,425,100), JOINT)]:
        bound = max(sum(entry(i,j,joint)*v[j] for j in range(4))/v[i]
                    for i in range(4))
        assert bound < cap
        print("Shared gradient factor", float(bound), "<", float(cap))


def density():
    """Sum over signed U,V,Z indices in each parity class."""
    lo, hi = (175,115,187), (199,132,209)
    pad = sqrt_units((2*PI_HI)**2 * (F(1,1492000**2) + F(1,7648**2)))
    cutoff2 = int((E*Q)**2)  # exact integer
    best = F(0)
    for box in product(range(5), repeat=3):
        lower = [l + F(i,5)*(h-l) for l,h,i in zip(lo,hi,box)]
        upper = [l + F(i+1,5)*(h-l) for l,h,i in zip(lo,hi,box)]
        # Round squared momenta DOWN, hence available disk radii UP.
        p2 = [[int((2*PI_LO*n*Q/L)**2)
               for n in range(int(L*E/(2*PI_LO))+1)] for L in upper]
        area = [0]*8
        for i,j,k in product(*(range(len(row)) for row in p2)):
            r2 = cutoff2 - p2[0][i] - p2[1][j] - p2[2][k]
            if r2 >= 0:
                parity = 4*(i%2) + 2*(j%2) + k%2
                multiplicity = 2**sum(n != 0 for n in (i,j,k))
                area[parity] += multiplicity*(isqrt(r2)+1+pad)**2
        best = max(best, 2*max(area)/(PI_LO*Q**2*prod(lower)))
    return best


def sources():
    d = density()
    assert d < F("3.56e-6")
    print("OM5 coherent density upper estimate", float(d))
    prefactor = F("3.56e-6")*(2*PI_HI)**3/2
    flux = prefactor*10*FLUX
    tide = prefactor*24*E**2*8*JOINT/(1-4*E**2)
    cubic = higher = seventh = F(0)
    for i in range(88):
        z = 187 + F(i,4)
        step = 2*PI_LO/(z + F(1,4))
        w = JOINT*4/z
        for m in range(1+int(E/step)):
            y = [E**2 - step**2*(m*m-n*n) for n in range(-m,m+1,2)]
            cubic = max(cubic, w*PI_HI/4*sum(y))
            higher = max(higher, w*128*sum(t**3/(1-4*t) for t in y))
            seventh = max(seventh, w*128*sum(t**3 for t in y))
    caps = list(map(F, (".023", ".083", ".024", ".039")))
    values = (cubic, higher, flux, tide)
    assert all(x < cap for x,cap in zip(values,caps))
    assert seventh < F(".044")
    print("HW cubic, HW higher, OM5 flux, OM5 tide", *map(float,values))
    print("Seventh alone (included in HW higher)", float(seventh))
    return sum(caps)


def wall_peak():
    """One original short gauge probe. Bound the connection peak in the short momentum band."""
    ix, iy = 1972000/(2*PI_LO), 9069/(2*PI_LO)
    grid = [F(".12") + i*F(".24")/64 for i in range(65)]
    weights = [1/k**2 for k in grid[:-1]] + [F(0)]
    assert 2*PI_LO*(13-F(1,3))/199 > E
    best = F(0)
    for u,v in product((F(0),F(1,3)), repeat=2):
        p2 = [int((2*PI_LO*Q)**2*(((i+u)/199)**2 + ((j+v)/132)**2))
              for i,j in product(range(-12,13), repeat=2)]
        total = F(0)
        for k,w,z in zip(grid[1:],weights,weights[1:]):
            assert (Q*k).denominator == 1
            upper = int(Q*k)**2
            r2 = [upper-p for p in p2 if p <= upper]
            radius = F(sum(isqrt(r)+1 for r in r2),Q)
            count = len(r2) + 2*(ix+iy)*radius + PI_HI*ix*iy*F(sum(r2),Q**2)
            total += (w-z)*count
        best = max(best,total)
    peak2 = best*F("6.325e-9")**2*209/PI_LO*F("1.001")**2
    assert peak2 < F(".032")**2
    print("Original short gauge peak <", sqrt_units(peak2)/Q)


def wall_example():
    """Gauge slope at two peak weights and losses with two broad short probes."""
    import numpy as np
    from scipy.integrate import simpson

    from wall_recipe import at
    results = []
    for n in (129,257):
        result = np.zeros(5)
        for rot in (False,True):
            for a,b in ((1,1e4),(1e4,3e5),(3e5,2.35e6)):
                ts = np.geomspace(a,b,n)
                grid = ts.copy()
                if b == 1e4:
                    grid[-1] = np.nextafter(b,0.)
                vals = np.array([[at(t,rot,True)[2],
                                  *at(t,rot,True,short_probes=True)[2:]] for t in grid])
                result += simpson(vals,x=np.log(ts),axis=0)
        assert np.all(result[2:] < [.066,.008,.022])
        # Column 2 is affine in the gauge peak and independent of the bulk probe.
        j54,j100 = result[:2]*1e3
        j32 = j54 + (.032-.054)*(j100-j54)/(.100-.054)
        np.testing.assert_allclose([j32,j100],[.104784,.276510],atol=1e-6,rtol=0)
        results.append(result)
    np.testing.assert_allclose(*results, rtol=3e-3)
    print("Modeled gauge slope at .032 and .100, room at .200 for .032", j32,j100,.200-j32)
    print("Wall one-loop examples (bulk, wall, mixing)", *(r[2:] for r in results))


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    conversion()
    local = sources()
    wall_peak()
    wall_example()
    loops = (sum(BULK_LOOP_COSTS),
             F(".026")+F(".008"), F(".024")+F(".022"))
    for a,b,floor in [(1,1,".487"), (2,1,".3229"),
                      (F("1.4"),F("1.4"),".326"), (1,F("1.77"),".302")]:
        x = F(".900") - F(".001") - a*local - b*loops[0]
        y = F(".845") - F(".001") - F(".040") - b*loops[1]
        c = F(".014") + b*loops[2]
        warp = F("1.484") - F(".001") - a*local - b*loops[0]
        f = F(floor)
        assert x > f and (x-f)*(y-f) > c*c and warp > f
        print(f"Source ×{float(a)}, loop ×{float(b)}: physical > {floor}, "
              f"warp magnitude >= {float(warp)} with the same bulk losses")
    print("Uniform 0.28 for the full EFT remains a separate assumption.")


if __name__ == "__main__":
    main()
