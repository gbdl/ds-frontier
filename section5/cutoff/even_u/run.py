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
import bound_u as bound
import lowest_u as lowest
import band
from winding import moments
from joint import B, u, radius, test_means, test_source
from modes import disks
from wall_u import wall_test

if not __debug__: raise SystemExit("Enable assertions!")
if sys.argv[1:]==['--cached']:
    print("Using supplied winding intervals.")
    mom={tuple(map(int,i)): B(v) for i,v in json.load(open("moments.json")).items()}
else:
    assert not sys.argv[1:]
    mom=moments()
test_means(mom)
test_source()
rows=[]
_,_,_,rnd=list(disks())
edges={}
step=Fraction(1,10**12)  # squared reference momentum in ky units
for m in (1,2):
    h=band.threshold(m)
    print("threshold m=",m,band.arb(h).sqrt()*2*B.pi()/band.Y)
    for tag,h2 in [('-',h-step),('+',h+step)]:
        name='u'+str(m)+tag
        edges[name]=(name,h2,h2)
        assert band.arb(h2).sqrt()*2*B.pi()/band.Y < B('.068')
    left,right=band.inventory(h-step),band.inventory(h+step)
    old=left.pop((2,0,0),[])
    new=right.pop((2,0,0))
    assert left==right
    assert old==([] if m==1 else [(0,1,1)])
    assert new==[(0,1,m)]
for cut in ('.01','.03','.062','.0675',*edges,'.068','.075','.085','.095','.10','.103','.11','.12','.125','.1275','.13','.14','.15','.16','.17','.18','.183'):
    if cut in edges: disk=edges[cut]
    else:
        fac=(10*Fraction(cut))**2
        disk=(cut,rnd[1]*fac,rnd[2]*fac)
    even,peak,evenpeak,bands=band.disk(disk)
    ball=B('1.05e-7')
    C,W=band.test_profiles(ball,peak)
    stationary,_=band.test_profiles(ball,peak,stationary=True)
    ln,err,J,_,_=band.joint(ball,even,peak,bands)
    A=B('.98')-2*err[2]
    shift=(B('4e-7')+err[1])/B('.98')
    s=u**2*ln[0]/stationary
    print("mean and joint profile displacement bounds",float(shift),float(s))
    assert W>stationary>C>B('.199') and stationary>B('.31')
    assert W>B('2.9') and shift<B('1.4e-5')<radius
    assert (B('2.38')*shift).exp()-1<B('34e-6') and B('.021')*shift<B('3e-7')
    assert s<ball<B('2.3e-7')
    assert B('.001')-B('4e-7')*radius-err[0]>B('.000999')
    assert A>0 and A*C>J**2
    wall_test(evenpeak,s)
    lo,hi=lowest.enclose(A,C,J,ln,peak,shift,s)
    inputs=bound.setup(s,evenpeak)
    *_,floor,reverse=bound.test('.068' if cut in edges or cut=='.01' else cut,inputs)
    assert reverse>B('.236') and floor>B('.0719')
    assert lo>B('.01638001') and hi<B('.01638128')
    assert shift<B('2.47e-6') and s<B('1.044e-7')
    assert band.U*s/(2*band.X)<B('5.76e-12')
    if cut in edges or cut in ('.0675','.068'):
        assert lo>B('.016380044') and hi<B('.016381252')
    if cut=='.12':
        assert lo>B('.016380038') and hi<B('.016381257')
    assert 2*B('.99')*floor/8>hi
    assert 2*B('.99')*B('.078')/4>hi
    rows.append((cut,*map(float,(shift,s,lo,hi,floor,reverse))))
# Beyond the last certified cutoff, test necessary margins of THIS
# certificate only. Do not use the amplitude cap or report a Hessian there.
f=(10*Fraction('.184'))**2
print("Diagnostic only at .184")
p=band.disk(('.184',rnd[1]*f,rnd[2]*f),diagnostic=True)
*_,other,rev=bound.test('.184',inputs)
assert p>4 and 2*B('.99')*other/8<B('.01638001')
assert B('.00000127')/B('.01638001')<B('78e-6')
assert B('.000001208')/B('.016380044')<B('74e-6')
print("cut     means    profiles    least positive curvature lower/upper    other sectors    minus warp")
for row in rows: print(*row)
print("PASS. See Reader.md for units, variational spaces and analytic inequalities.")
