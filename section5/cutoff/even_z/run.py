"""Run from any directory with python-flint==0.9.0. Default recomputes
the entire winding sum. --cached uses the enclosed moments instead.
See Reader.md for the inputs and the precise meaning of the norms.
"""
from pathlib import Path
from fractions import Fraction
import sys, os, json
here=Path(__file__).resolve().parent
base=here.parent
sys.path[:0]=[str(base/'xy_fibre'),str(base/'scope062')]
os.chdir(base/'xy_fibre')
import bound_z as bound
import lowest_z as lowest
import band
from winding import moments
from joint import B, u, radius, test_means, test_source
from modes import disks
from wall062 import wall_test

if not __debug__: raise SystemExit("Enable assertions!")
if sys.argv[1:]==['--cached']:
    print("Using supplied winding intervals.")
    mom={tuple(map(int,i)): B(v) for i,v in json.load(open("moments.json")).items()}
else:
    assert not sys.argv[1:]
    mom=moments()
test_means(mom)
test_source()
inputs=bound.setup()
threshold,_,_,rnd=list(disks())
rows=[]
limits=[]
z0=(2*Fraction('8276.37389')/Fraction('196.491773'))**2
edge=Fraction(1,10**12)   # in ky squared units
assert band.lattice(z0-edge)==band.lattice(z0+edge)
assert band.lattice(edge)==[0]
for cut in ('.01','vertical','.02','.03','.04','.05','.0585','.062','z-','z+','.064','.065','.066','.0675'):
    if cut=='vertical':
        disk=threshold
    elif cut.startswith('z'):
        e=z0-edge if cut=='z-' else z0+edge
        disk=(cut,e,e)
    else:
        fac=(10*Fraction(cut))**2
        disk=(cut,rnd[1]*fac,rnd[2]*fac)
    even,peak,evenpeak,nrows=band.disk(disk)
    # Recheck existence in the enlarged active block at every cutoff.
    ball=B('1.24e-7')
    C,W=band.test_profiles(ball,peak)
    stationary,_=band.test_profiles(ball,peak,stationary=True)
    ln,err,J,_,_=band.joint(ball,even,peak,nrows)
    A=B('.98')-2*err[2]
    shift=(B('4e-7')+err[1])/B('.98')
    s=u**2*ln[0]/stationary
    assert W>stationary>C>B('.197') and stationary>B('.25')
    assert shift<B('3.12e-6') and s<B('1.23e-7')
    assert band.Z/(2*band.X)*s<B('7.2e-12')
    print("mean and profile displacement bounds",float(shift),float(s))
    assert W>B('2.9') and W>C and shift<B('1.4e-5')<radius
    assert (B('2.38')*shift).exp()-1<B('34e-6') and B('.021')*shift<B('3e-7')
    assert s<ball<B('2.3e-7')
    assert B('.001')-B('4e-7')*radius-err[0]>B('.000999')
    # Apply ||R||<=8 after taking the lower comparison in (xi,chi).
    old=(A/64+C-((A/64-C)**2+4*(J/8)**2).sqrt())/2
    assert old>B('.015') and old<B('.016')
    wall_test(evenpeak,s)   # conservative 2070 peak even at smaller cutoffs
    limits.append((cut,*lowest.enclose(A,C,J,ln,peak,shift,s)))
    if cut in ('.01','vertical'):
        rows.append((cut,float(C),float(old),None,None))
        continue
    metric,flux,wall,xy,xz,yz,floor,reverse=bound.test('.064' if cut.startswith('z') else cut,inputs)
    assert metric>B('.532') and flux>B('.919') and wall>B('.779')
    assert xy<B('.043') and xz<B('.000005') and yz<B('.000003')
    assert floor>B('.48') and reverse>B('.78')
    # Convert coefficient to Hessian and to the unweighted field units.
    assert 2*B('.99')*floor/8 > B('.118')
    assert 2*B('.99')*B('.04')/4>B('.016385')
    rows.append((cut,float(C),float(old),float(floor),float(reverse)))
print("cut    xyz Hessian   mean+xyz Hessian   new coefficient   minus warp coefficient")
for row in rows: print(*row)
print("cut    minimum active curvature bracket (display rounded)")
for row in limits: print(*row)
assert B('.00000152')/B('.01637989') < B('.000093')
print("PASS reference trial spaces. See the action, gauge and analytic inequalities in Reader.md.")
