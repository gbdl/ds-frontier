"""Relative Hessian tests and numerical stationary points. See Calculation.md."""
from model import *
import time
@lru_cache(None)
def ref(cut):
    f=lambda y:get(y,{},1,cut)
    m=stationary(f,z)
    s=stationary(f,np.eye(10)[0]*(-.11))
    H=hess(f,m);v=f(m)[0];B=f(s)[0]-v
    t,k=valley(H)
    return m,s,H,v,B,t,k
def linear(cut=1450,mu=.2):
    m,s,H,v,B,t,k=ref(cut)
    f=lambda y:get(y,{},1,cut)
    print('reference min, barrier, d2/dlogVol2, valley G/M4^2 (lengths only)',v,B,k,.5+np.linalg.norm((T@t)[:7])**2)
    print('operator: shifts in E, B, logVol, curvature (direct, shift, total), largest |relative Hessian eigenvalue change|. E, B and curvatures FRACTIONAL')
    out={}
    for op in labels[1:]+['massive']:
        fn=lambda y:get(y,{op:1},mu,cut,False)
        a,g=fn(m);dx=-np.linalg.solve(H,g);ds=vol@dx
        h=hess(fn,m)
        # displacement term: directional derivative of H along dx, step small in field units
        norm=np.linalg.norm(dx)
        step=.00002/norm
        dH=(hess(f,m+step*dx)-hess(f,m-step*dx))/(2*step)
        r=t@h@t/k; rr=t@dH@t/k
        eig=eigh(h+dH,H,eigvals_only=True)
        out[op]=np.array([a/v,(fn(s)[0]-a)/B,ds,r,rr,r+rr,max(abs(eig))])
        print(op,*('%.6g'%z for z in out[op]))
    return out
def branch(cs,mu,cut=1150):
    m,s,H,v,B,t,k=ref(cut)
    fn=lambda y:get(y,cs,mu,cut)
    M=stationary(fn,m);S=stationary(fn,s)
    D2=hess(fn,M);Hs=hess(fn,S)
    assert np.linalg.eigvalsh(D2)[0]>0 and (np.linalg.eigvalsh(Hs)<0).sum()==1 and beta_curv(M,cs,mu)>0
    return np.array([fn(M)[0]/v-1,(fn(S)[0]-fn(M)[0])/B-1,(M-m)@vol,valley(D2)[1]/k-1,eigh(D2,H,eigvals_only=True)[0]])
def critical(cs,guessmu,fold,cut=1150,guess=None):
    m,s,H,v,B,t,k=ref(cut)
    # The sign of the volume Schur complement is the sign of the soft Hessian pivot.
    from scipy.linalg import null_space
    N=null_space(vol[None,:]); d=vol/(vol@vol)
    def eq(y):
        mu=guessmu*np.exp(y[-1])
        fn=lambda x:get(x,cs,mu,cut)
        a,g=fn(y[:-1])
        if fold:
            h=hess(fn,y[:-1]);f=N.T@h@d
            a=d@h@d-f@np.linalg.solve(N.T@h@N,f)
        return np.r_[g,a/(k if fold else v)*.05]
    if guess is None: guess=(.6*m+.4*s if fold else m-.1*(s-m),guessmu)
    result=root(eq,np.r_[guess[0],np.log(guess[1]/guessmu)],tol=2e-9,options={'eps':1.e-9})
    y=result.x[:-1];mu=guessmu*np.exp(result.x[-1]);fn=lambda x:get(x,cs,mu,cut)
    h=hess(fn,y)
    assert np.max(abs(eq(result.x)))<2.e-8 and np.linalg.eigvalsh(N.T@h@N)[0]>0 and beta_curv(y,cs,mu)>0,(result.message,mu,max(abs(eq(result.x))))
    assert (not fold and np.linalg.eigvalsh(h)[0]>0) or (fold and abs(np.linalg.eigvalsh(h)[0])<1e-6)
    print('fold' if fold else 'zero',cs,cut,mu,'E',fn(y)[0],'dlogvol',vol@(y-m),'eig12',np.linalg.eigvalsh(h)[:2],flush=True)
    return y,mu
if __name__=='__main__':linear()
