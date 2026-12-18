"""Rebuild the operator classification tables with one CPU thread and check normalization and convergence."""
import os,sys,subprocess,csv,math
from pathlib import Path
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[name]='1'
here=Path(__file__).resolve().parent
def run(file,*args,log):
    print('checking',file,*args,flush=True)
    with open(here/log,'w') as f:subprocess.run([sys.executable,'-B',file+'.py',*map(str,args)],cwd=here,stdout=f,check=True)
def rows(name):
    with open(here/name) as f:return {tuple(row.values())[:-3]:list(map(float,tuple(row.values())[-3:])) for row in csv.DictReader(f)}
def check(a,b,tol):
    A,B=rows(a),rows(b);assert A.keys()==B.keys()
    diffs=[(abs(x/y-1) if y else (0 if x==0 else math.inf),k) for k in A for x,y in zip(A[k],B[k])]
    print('maximum relative difference',a,b,max(diffs));assert max(diffs)[0]<tol
def invariants():
    import numpy as np
    from leading import coeffs,geom,ref,t8pair,integrate,terms
    from dual_test import evaluate
    m,s,_,_,B,_,_=ref(2200)
    for y in (m,s):
        r,err=integrate(y,12)
        assert abs(err[0]/B)<1e-24 and abs(err[1]/B)<3.e-16
        assert np.max(np.abs(evaluate(y,12,True)/B))<2.e-15
        # independent t8(F,F,R,R) at an arbitrary point from the pair definition
        f,(R,*_)=coeffs(y);R=R[0,:6,:6,:6,:6];f=f[:6,:6]
        i,j,t=t8pair(6);g=R[i,j].reshape(len(i),-1);ff=f[i,j]
        direct=2*np.einsum('abcd,a,b,cd',t,ff,ff,g@g.T)
        x=np.einsum('ab,bcij->acij',f,R);v=np.einsum('ab,baij->ij',f,R)
        short=2*(8*(2*np.sum(x*x)+np.sum(x*x.swapaxes(0,1)))-4*(np.sum(R*R)+np.sum(v*v)))
        assert math.isclose(direct,short,rel_tol=1e-12)
    static_rows=rows('static-2200-12.csv')
    for name,val in [('Ric.J',1.2371172675756788e-8),('R.I',2.97308476e-12),('Riem2-2DH2',-1.73239655e-9),('t8.trF2trF2',-1.2176340389e-12)]:
        assert math.isclose(static_rows[name,][-1],val,rel_tol=2.e-7)
    print('integrated form identities, t8 normalization, pure array and reference values agree')
if __name__=='__main__':
    for c,n in [(1450,10),(2200,10),(2200,12)]:run('classify',c,n,log='static-%d-%d.log'%(c,n))
    for c,n in [(1450,6),(2200,8),(2200,10)]:run('envelopes',n,c,log='envelopes-%d-%d.log'%(c,n))
    for c,n in [(1450,360),(2200,440)]:run('leading',c,n,log='leading-%d-%d.log'%(c,n))
    for n in (10,12):run('dual_test',2200,n,log='dual-2200-%d.log'%n)
    for file in ('bulk_wave','plane_bounds','ward_checks'):run(file,log=file+'.log')
    check('static-2200-10.csv','static-2200-12.csv',.0001)
    check('static-1450-10.csv','static-2200-10.csv',.002)
    check('envelopes-2200-8.csv','envelopes-2200-10.csv',.003)
    check('envelopes-1450-6.csv','envelopes-2200-8.csv',.012)
    check('leading-1450-360.csv','leading-2200-440.csv',.002)
    invariants()
    print('all classification checks passed')
