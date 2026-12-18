"""Reproduce the barrier comparison. Run from this folder with Python 3, NumPy, SciPy."""
from pathlib import Path
import os, sys, csv
if not __debug__:
    raise RuntimeError('Run with Python assertions enabled.')
here = Path(__file__).resolve().parent
sys.path[:0] = [str(here/'survey'), str(here)]
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from scipy.optimize import brentq, root
from survey import ref, get, U, geom, hess, valley, vol, spectral
from winding.winding_heat import heat

def table(fn):
    with (here/'survey'/fn).open() as f:
        return list(csv.DictReader(f))

def close(x, y, tol=0.0006):
    assert np.isfinite(x) and abs(x/y-1)<tol, (x,y)

cut=2200
m,s,H,V,B,t,k=ref(cut)
print('Fixed flux, image cutoff',cut)
print('Reference volume ratio, barrier / minimum',np.exp(vol@(s-m)),B/V)
close(np.exp(vol@(s-m)),2.1945)
close(B/V,1.0155)
for name,x in [('minimum',m),('saddle',s)]:
    print(name,'lengths and shears',geom(x)[:2])
# Illustrative source responses in §5.6, evaluated at fixed flux.
rX, rY, rU, rV, rF, rW, rZ = geom(s)[0] / geom(m)[0]
volume_ratio = np.exp(vol @ (s-m))
om5_ratio = rF * rW / volume_ratio**2
hw_ratio = 1 / (volume_ratio * rZ * (rX * rU)**2)
assert round(om5_ratio, 4) == 0.2491 and round(hw_ratio, 4) == 0.2072
print('Term                                      p   Planck scale    paper scale')
# Check both columns at the precision printed in the paper.
display=iter([(-1.82e-32,-1.02e-31),(-2.42e-33,-1.36e-32),(-6.03e-34,-3.39e-33),(1.10e-7,8.80e-7),(-2.79e-9,-2.24e-8),(2.97e-12,9.51e-11),(-1.27e-14,-1.62e-12),(4.58e-13,5.87e-11),(-3.66e-7,-4.69e-5)])
def row(label,p,value,scale,target):
    S=value/scale**p
    close(S,target,.003)
    assert tuple(float(format(x,".3g")) for x in (value,S))==next(display),label
    print(f'{label:40s} {p:2d}  {value:+.6e}  {S:+.6e}')
for label,target in [('B (Riem2)^2',-1.0224e-31),('B G8',-1.3608e-32),('B (dG2)^2',-3.3891e-33)]:
    row(label,6,(U(label,s,cut)[0]-U(label,m,cut)[0])/B,.75,target)
# The local wall integrals are costly. Read the two endpoint quadratures.
# verify_classification.py and verify_operator_values.py regenerate them.
def diff(r):
    return float(r['Usaddle/B'])-float(r['Umin/B'])
static={r['term']:diff(r) for r in table('static-2200-12.csv')}
for key,p,target in [('Riem.HH',3,8.800e-7),('H2.H2',3,-2.235e-8),('R.I',5,9.514e-11),('I2',7,-1.624e-12)]:
    row(key,p,static[key],.50,target)
paired={r['term']:diff(r) for r in table('paired-2200-12.csv')}
close(paired['8 metric']+paired['8 flux'],paired['8 paired'])
row('Q background',7,paired['8 paired'],.50,5.866e-11)
# Full proper-time sum at both endpoints, checked against the reflection insertion.
w=[]
for x in (m,s):
    a=heat(x,cut,Mw=1.)[1]
    close(a,-2*spectral(x,cut,7)[0],1e-9)
    w.append(a/B)
row('Q winding',7,w[1]-w[0],.50,-4.68586e-5)
assert next(display,None) is None
slope=(w[1]-w[0])/.50**7
print('First order change in percent per unit wall action coefficient',100*slope)
print('First order change in percent per unit positive phase coefficient (action coefficient -1/2)',-50*slope)
print('Separate direct terms at Planck scale',paired['8 metric'],paired['8 flux'])
print('Winding / barrier at paper wall scale, minimum then saddle',np.array(w)/.50**7)
rr=next(r for r in table('catalogue-2200-9.csv') if (r['sector'],r['d'],r['derivatives'],r['product'])==('plane','4','0','RR'))
bounds=np.array([float(rr[k]) for k in ('norm_min','norm_sad')])
print('Plane R^2 unit-norm estimate at Planck scale',bounds,'sum',sum(bounds))
close(sum(bounds),6.10e-10)

# Direct wall estimates in the reduced products of Classification.md.
for d,target in [(4,2.388e-6),(6,2.330e-8),(8,4.310e-10)]:
    candidates=[(float(r['sum_over_B'])/.50**(d-1),r['background'])
                for r in table('envelopes-2200-10.csv')
                if r['calculation']=='direct' and int(r['d'])==d and
                'F' not in r['background'] and len(r['background'].split())>=3]
    value,label=max(candidates)
    close(value,target)
    print('Wall products at d =',d,'count',len(candidates),'largest estimate',value,label)

# Move both stationary points in the potential with one insertion.
# Use the longer image sum also for the wave correction. The survey screening
# files use a shorter sum for this rapidly converging part.
def follow(which,c):
    def f(y):
        v,g=get(y,{},1.,cut)
        if which=='bulk':
            u,j=U('B (Riem2)^2',y,cut)
            a=c/.75**6
        else:
            u,j=spectral(y,cut,7)
            a=-2*c/.50**7
        return v+a*u,g+a*j
    def solve(start,negative):
        sol=root(lambda x:f(x)[1],start,jac=lambda x:hess(f,x),tol=1.e-10)
        y=sol.x
        assert np.max(np.abs(f(y)[1]))<2.e-9,(which,c,sol.message,sol.fun)
        h=hess(f,y)
        ev=np.linalg.eigvalsh(h)
        assert sum(ev<0)==negative and min(abs(ev))>1.e-8
        return y,f(y)[0],valley(h)[1]
    M,v,curv=solve(m,0)
    S,u,_=solve(s,1)
    return np.array([(u-v)/B-1,v/V-1,np.exp(vol@(M-m))-1,curv/k-1])
q=follow('wall',1.)
print('Finite change in percent at unit wall action coefficient',100*q[0])
assert float(format(q[0],'.3g'))==-4.69e-5
print('Unit wall coefficient, fractional changes in barrier, minimum energy, volume at minimum, relaxed log-volume second derivative',q)
for x,y in zip(q,[-4.6858e-5,5.355e-5,7.075e-6,-2.806e-5]):
    close(x,y,.003)
for kind,loss,guess in [('wall',.01,214.),('wall',.1,2191.),('bulk',.01,9.82e28)]:
    res=brentq(lambda a:follow(kind,a*guess)[0]+loss,.5,1.5,xtol=3.e-9)
    c=guess*res
    close(c,guess)
    print(kind,'fraction lost',loss,'coefficient',c,'changes',follow(kind,c))
    if kind=='wall' and loss==.01:
        print('Equivalent M ell_11 for this term alone at c=1',.50/c**(1/7))
print('Barrier checks passed.')
