"""Feasibility test at 0.062 / ell11. Run python scope.py [--cached].
Requires the sibling xy_fibre directory. The inventory uses the homogeneous
reference scalar Laplacian on frame coefficients. The coupled Hessian
calculation is in ../bound062/run.py.
"""
import os
import sys
from pathlib import Path
from itertools import product
from fractions import Fraction

old = Path(__file__).resolve().parent.parent / 'xy_fibre'
sys.path.insert(0, str(old))
os.chdir(old)
import modes
from means import B, X,Y,U,V,F,W,Z,angles,k

_, lo, hi = list(modes.disks())[-1]
fac = Fraction(31,50)**2
modes.disks = lambda: [('0.062 / ell11, xy sector only',lo*fac,hi*fac)]
import check  # rerun original active-disk assertions
from wall062 import wall_test
wall_test(check.peak, check.u * check.ds)

L = B('.062')
p = 2*B.pi()
ku,kv,kz = p/U,p/V,p/Z
assert max(ku,kv,kz) < L < 2*min(ku,kv,kz)
assert (ku**2+kv**2+kz**2).sqrt()>L
assert 13*p/F>L and p/W>L
assert 12*(B(5)/6-angles[2]*W/F)+L*W/p < 12
# For zero fibre the xy shifts can be rounded to the nearest integers.
# Allow rounding each to the nearest allowed glide parity (or choose
# nearby generic xy labels). The paired levels are well inside.
for n,q in [('uz', ku**2+kz**2),('vz',kv**2+kz**2),('uv',ku**2+kv**2)]:
    assert q+4*(k**2+(p/Y)**2) < L**2
    print(n, 'short-axis cost', float(q.sqrt()))
# Bulk half-translation requires u+v+z+i+j even. Absolute short
# labels a,b,c are 0 or 1. On the cover the horizontal oscillator
# spacing in squared momentum is 2 omega, degeneracy 4i.
# Both glides exchange opposite fibre labels, so list i>0 only.
bulk, wall, first = set(), set(), {}
coeff = 0
for i,j in product(range(1,13),range(-12,2)):
    vert = p**2*((i/F)**2+((j+B(5)*i/6)/W-angles[2]*i/F)**2)
    omega = 4*p*i/(X*Y)
    if vert+omega < L**2:
        wall.add((i,j))  # one physical wall, no half-translation restriction
    else:
        assert vert+omega > L**2
    for a,b,c in product(range(2),repeat=3):
        if (a+b+c+i+j)%2: continue
        cost = vert+(a*ku)**2+(b*kv)**2+(c*kz)**2+omega
        if cost>L**2: continue
        assert cost<L**2
        # There are glide-invariant scalar combinations. A and B each
        # reverse i, so only AB can stabilize the signed short labels.
        # AB negates nu,nv. If both vanish, AB sends the y Fourier
        # guiding label r to -r-2i mod 4i (y -> 1/2-y, t -> t-2y+1).
        # With an exchanged pair, both signs of the involution occur,
        # irrespective of its phases. Then average with the other
        # fibre sign. The same reasoning applies with cosine z parity.
        if not a and not b:
            assert sum((-r-2*i)%(4*i)==r for r in range(4*i))==2 < 4*i
        bulk.add((i,j))
        levels = ((L**2-cost)/(2*omega)).floor().unique_fmpz()
        assert levels is not None
        # size estimate only, ignoring glide stabilizers and constraints.
        # 2 conjugate signs, 4i guiding centres, glide volume factor 1/4.
        coeff += 2*i*int(levels+1)*2**(a+b)
        if (i,j,a,b,c)==(1,-1,0,0,0):
            print("First fibre pair, oscillator levels on cover", int(levels+1))
        for axis,l in zip('uvz',(a,b,c)):
            if l and (axis not in first or cost < first[axis][0]):
                first[axis]=(cost,(i,j))
for axis in 'uvz':
    c,f = first[axis]
    print(axis, "first mixed fibre cost before glide projection",float(c.sqrt()),f)
print('Nonzero bulk fibre pairs after half-translation, before glides',len(bulk),sorted(bulk))
print('Neutral wall fibre pairs before glides',len(wall))
print('Approximate nonzero-fibre bulk waves per scalar component', coeff)
assert len(bulk)==17 and len(wall)==19

# Localized-gradient feasibility test, one fixed SIGNED fibre and
# fixed u,v parities in cover norm. At this cutoff parity fixes |nu|,
# |nv| and then |nz|; at most four sign choices as triple labels cost
# too much. For each short label, xy unitary magnetic heat kernel
# is dominated by the free rectangular torus kernel (periodize the
# planar kernel with phases of modulus one). Truncated projector
# diagonal <= exp(t*L^2) * kernel diagonal, t=L^-2. Bound each free
# Fourier Gaussian sum by 1+integral. Normalize to unit volume.
C = B(1).exp()*(1+X*L/(4*B.pi()).sqrt())*(1+Y*L/(4*B.pi()).sqrt())
# Divide by spectral gap to convert to gradient norm in k units.
# When all short labels vanish only one term contributes. Otherwise
# there are <=4 terms, each with at least the smallest short cost.
M = k*C.sqrt()*max(1/B('.01231'), 2/min(ku,kv,kz))
assert M<B('1.04')
print("Peak per unit k-normalized gradient in a fixed new reference block",float(M))
print("For the coupled bulk/Cartan Hessian, see bound062/run.py.")
