"""Nonlinear static insertions on the pure OM5 profile at the HW wall.
Periodic heat kernel solves the five-dimensional Poisson equation. The source
is offset from the wall in z. Here the five-dimensional base is rectangular.
"""
from local_terms import *
from families import bg
from full_wall import extra
def rule(n,edges):
    x,w=np.polynomial.legendre.leggauss(n);lo,hi=edges[:-1,None],edges[1:,None]
    return ((hi+lo+(hi-lo)*x)/2).ravel(),((hi-lo)*w/2).ravel()
def grid(n,L):
    edges=np.r_[0,np.arange(5,np.log2(L/2))]
    return rule(n,np.r_[0,2**edges[1:],L/2])
def theta(x,w,L,n):
    # L times periodic normalized heat kernel at 4t=w^2
    T=np.empty((3,len(x),len(w)))
    cut=w<L*.5
    a=w[cut];im=np.arange(-3,4);y=x[:,None,None]+L*im[None,None,:]
    g=L/(np.sqrt(pi)*a[:,None])*np.exp(-(y/a[:,None])**2)
    T[0,:,cut]=g.sum(2).T;T[1,:,cut]=(-2*y/a[:,None]**2*g).sum(2).T
    T[2,:,cut]=((4*y*y/a[:,None]**4-2/a[:,None]**2)*g).sum(2).T
    k=2*pi*np.arange(9)/L;g=np.exp(-(k[:,None]*w[~cut]/2)**2);g[1:]*=2
    # Contract the nine Fourier modes explicitly. Some Accelerate builds
    # report spurious floating-point exceptions for the complex matrix product.
    for j in range(3):
        T[j][:,~cut]=np.einsum('ik,kt->it',np.exp(1j*x[:,None]*k)*(1j*k)**j,g).real
    return T
def calc(y,n):
    (X,Y,U,V,F,W,Z),_,unit=geom(y)
    Ls=np.array([X,Y,U,V,Z])/2
    grids=[grid(n,L) if i<2 else rule(n,np.array([0.,L/2])) for i,L in enumerate(Ls[:4])]
    x,wt=zip(*grids)
    h,w=rule(n+2,np.arange(1.,np.ceil(np.log2(X))+2))
    r=2**h;dt=w*np.log(2)*r*r/2
    C=32*base.Q/(X*Y*U*V*Z)
    T=[theta(a,r,L,n) for a,L in zip([*x,np.array([Z/4])],Ls)]
    def pair(a,b):return (a[:,None,:]*b[None,:,:]).reshape(-1,len(r))
    def field(*I):
        A,B,D,E=[T[k][I.count(k)] for k in range(4)];Z0=T[4][0,0]
        ab,uv=pair(A,B),pair(D,E)
        if not I: # stable subtraction of the spatial zero mode
            return -C*((np.dot((ab-1)*dt*Z0,uv.T))+((uv-1)*dt*Z0).sum(-1)[None,:]+(dt*(Z0-1)).sum())
        return -C*(np.dot(ab*dt*Z0,uv.T))
    K=1+field();g=[field(i) for i in range(4)]
    gg=sum(x*x for x in g)
    diag=sum(field(i,i) for i in range(4))
    ghg=sum((2 if i!=j else 1)*g[i]*g[j]*field(i,j) for i in range(4) for j in range(i+1))
    weights=np.outer(np.outer(*wt[:2]).ravel(),np.outer(*wt[2:]).ravel())*16/np.prod(Ls[:4])
    avg=lambda x:np.sum(weights*x)
    # R_ij = (L_ij - delta_ij Delta L)/3 + a L_i L_j + (1/9) delta_ij |dL|^2, L=log K
    # projected on (delta_ij |dh|^2 - h_i h_j): the a term drops out.
    ricHH=K**(-3)*(((-2*diag*gg-ghg)/K+3*gg*gg/K**2)/3+gg*gg/(3*K**2))
    H4=K**(-5)*gg*gg
    # Keep 4x4 matrices in small blocks for the cubic contraction.
    # With all plane factors flat, H=*_base d log K and its fibre derivative vanishes.
    sec={(i,j):field(i,j) for i in range(4) for j in range(i+1)}
    result=np.zeros(3)
    for start in range(0,K.shape[0],32):
        sl=slice(start,start+32);k=K[sl][:,:,None,None]
        dl=np.stack([a[sl] for a in g],-1)[...,None]/k
        p=np.einsum('...ik,...jk->...ij',dl,dl);Id=np.eye(4)
        dd=np.stack([sec[max(i,j),min(i,j)][sl] for i in range(4) for j in range(4)],-1).reshape(*k.shape[:2],4,4)/k-p
        tr=lambda M:np.trace(M,axis1=-2,axis2=-1)[...,None,None]
        # Keep the two singleton axes, as in tr(), for pointwise multiplication by K.
        norm=lambda M:np.einsum('...ij,...ji->...',M,M)[...,None,None]
        S=-dd/3+p/9-Id*tr(p)/18
        T=dd/6-5*p/36+Id*tr(p)/18
        r2=8*norm(S)+4*tr(S)**2+24*norm(T)+60*tr(p)**2/6**4
        DH=dd-2*p/3+Id*tr(p)/3
        rb=2*S+tr(S)*Id+6*T
        rf=tr(T)-5*tr(p)/36
        values=[r2/k,(r2-2*norm(DH))/k,(np.einsum('...ij,...jk,...ki->...',rb,rb,rb)[...,None,None]+6*rf**3)*k**(-5/3)]
        assert all(a.shape==k.shape for a in values)
        result+=[np.sum(weights[sl]*a[...,0,0]) for a in values]
    v=profile(y,2)
    print(n,'mean h, rms, min K, check Parseval for Laplacian, IBP for cubic',avg(K-1),np.sqrt(avg((K-1)**2)),K.min(),avg(diag**2)/v,avg(ghg)/avg(diag*gg))
    _,_,a,G,f,_,_=bg(y)
    # Restore the twist and one-fibre-leg flux. Their powers follow from the metric.
    H2=gg*K**(-8/3)+G**2*K**(-5/3)
    Rw=-.5*(gg*K**(-8/3)+a*a*K**(-5/3))
    I=f*f*K**(-4/3)
    full=[avg(K**(1/3)*v) for v in [Rw**2,Rw*H2,H2**2,Rw*I,H2*I,I**2,I]]
    extra2=extra(y,K,[v/K for v in g],{(i,j):h/K-g[i]*g[j]/K**2 for (i,j),h in sec.items()},weights)
    return unit/Z*np.array([*extra2,avg(ricHH),avg(-.5*diag*gg),avg(H4),*result,*full])
if __name__=='__main__':
    m,s,H,V,B,t,k=ref(2200)
    for n in [4,6,8,10]:
        a=calc(m,n);b=calc(s,n)
        extra2=(b[:3]-a[:3])/B; slope=(b[3:]-a[3:])/B
        print(n,'dB/B for Ric.H.H, its cubic piece, H4, Riem2, Riem2-2 DH2, Ric3',slope[:6])
        ident=2*slope[0]/9-slope[2]/12
        print(n,'extra Riem2, extra DH2, combined paired total, total Ric.H.H',*extra2[:2],ident+extra2[0]-2*extra2[1],slope[0]+extra2[2])
        print(n,'identity, relative subtraction error',ident,slope[4]/ident-1)
        if n>=10:assert abs(slope[4]/ident-1)<.0001
        print(n,'including twist, fluxes, magnetic field: Rscalar^2, R.H2, H4, R.I, H2.I, I2, I',slope[6:])
        gi=(terms(s)['W matched gauge']-terms(m)['W matched gauge'])/B
        print(n,'matched YM, extra fractional barrier shift from 1/K alone, accounting for 2pi',2*pi*(slope[-1]-gi))
