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
import bound
import lowest
from winding import moments
from joint import B, u, radius, test_joint, test_profiles, test_means, test_source
from modes import disks, modes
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
for cut in ('.01','vertical','.02','.03','.04','.05','.0585','.062'):
    if cut=='vertical': disk=threshold
    else:
        fac=(10*Fraction(cut))**2
        disk=(cut,rnd[1]*fac,rnd[2]*fac)
    even,peak=modes(*disk)
    # Recheck existence in the x,y block at every cutoff.
    ball=B('2.45e-7')
    C,W=test_profiles(ball,peak)
    ln,err,J=test_joint(ball,even,peak)
    A=B('.98')-2*err[2]
    shift=(B('4e-7')+err[1])/B('.98')
    s=u**2*ln[0]/C
    assert W>B('2.9') and W>C and shift<B('1.4e-5')<radius
    assert (B('2.38')*shift).exp()-1<B('34e-6') and B('.021')*shift<B('3e-7')
    assert s<B('2.3e-7')<ball
    assert B('.001')-B('4e-7')*radius-err[0]>B('.000999')
    # Apply ||R||<=8 after taking the lower comparison in (xi,chi).
    old=(A/64+C-((A/64-C)**2+4*(J/8)**2).sqrt())/2
    assert old>B('.013') and old<B('.015')
    wall_test(peak,s)   # conservative 2070 peak even at smaller cutoffs
    limits.append((cut,*lowest.enclose(A,C,J,ln,peak,shift,s)))
    if cut in ('.01','vertical'):
        rows.append((cut,float(C),float(old),None,None))
        continue
    metric,flux,wall,xy,xz,yz,floor,reverse=bound.test(cut,inputs)
    assert metric>B('.561') and flux>B('.919') and wall>B('.799')
    assert xy<B('.0395') and xz<B('.000005') and yz<B('.000003')
    assert floor>B('.52') and reverse>B('.82')
    # Convert coefficient to Hessian and to the unweighted field units.
    assert 2*B('.99')*floor/8 > B('.12')
    assert 2*B('.99')*B('.04')/4>B('.016385')
    rows.append((cut,float(C),float(old),float(floor),float(reverse)))
print("cut    xy Hessian   mean+xy Hessian   new coefficient   minus warp coefficient")
for row in rows: print(*row)
print("cut    minimum active curvature bracket (display rounded)")
for row in limits: print(*row)
print("PASS reference trial spaces. See the action, gauge and analytic inequalities in Bounds.md.")
