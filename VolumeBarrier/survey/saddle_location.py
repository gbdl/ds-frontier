"""Locate the barrier using log volume as a coordinate and relaxing all shapes.
Lengths are full periods in ell_11 units. This is a static potential test.
"""
from pathlib import Path
import sys,os
os.environ['OPENBLAS_NUM_THREADS']='1'
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from response import ref,vol,geom,hess,get,valley,T,beta_curv
import numpy as np
from scipy.linalg import null_space
from scipy.optimize import brentq
def trace(cut=2200):
    m,s,_,v,B,_,_=ref(cut)
    f=lambda y:get(y,{},1,cut)
    N=null_space(vol[None,:]); e=vol/(vol@vol)
    def shape_hessian(H):
        # The columns of N span the directions at fixed volume.
        # Evaluate N^T H N directly, including every mixed derivative.
        Q = np.einsum("ia,ij,jb->ab", N, H, N)
        assert np.isfinite(Q).all()
        return Q

    # Along the fixed-shape rho ray in the paper, log(V7/V7_min)=10 log(rho/rho_min).
    ray=np.linalg.solve(T,np.array([2.5,2.5,1,1,1,1,1,0,0,0])/10)
    assert abs(vol@ray-1)<1.e-12
    freeze=brentq(lambda t:f(m+t*ray)[1]@ray,.01,1.5)
    x=float(vol@(s-m));u=np.zeros(9)
    print('cut',cut,'fixed-shape radial maximum at log volume',freeze,'V7 ratio',np.exp(freeze),'rho ratio',np.exp(freeze/10),'barrier / relaxed barrier',(f(m+freeze*ray)[0]-v)/B)
    for t in np.r_[np.linspace(0,x,41),x+.02,x+.10]:
        point=lambda u:m+t*e+N@u
        for _ in range(9):
            dy=N.T@f(point(u))[1]
            if np.max(abs(dy))<1e-12:break
            u=u-np.linalg.solve(shape_hessian(hess(f,point(u))),dy)
        y=point(u);V,g=f(y);H=hess(f,y);q=np.linalg.eigvalsh(shape_hessian(H))[0]
        assert np.linalg.norm(N.T@g)<1.e-9 and q>0 and beta_curv(y,{},1)>0
        if 0<t<x:assert e@g>0
        if t>x:assert e@g<0
        if t in (0,x,x+.10):
            print('log volume',t,'V',V,'dV/dlogVol',g@e,'relaxed second derivative',valley(H)[1],'min shape pivot',q)
            print('lengths, shears',geom(y)[:2])
        if t==x:
            assert np.max(abs(y-s))<1.e-9
            print('log length ratios',np.log(geom(y)[0]/geom(m)[0]),'volume ratio',np.exp(t),'equivalent rho ratio',np.exp(t/10),'barrier / Vmin',B/v)
    return x
if __name__=='__main__':
    np.set_printoptions(precision=10);a,b=map(trace,[1450,2200]);assert abs(a-b)<.001
