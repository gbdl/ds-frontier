"""Intrinsic wall Riemann and normal flux on the warped nil metric.
Build the polynomials in log K derivatives once in an orthonormal frame."""
from families import *
nx=10
def forms(y):
    (X,Y,U,V,F,W,Z),(dx,dy,dw),_=geom(y)
    l=8*base.Q/(U*V*F*Z)
    h=np.zeros((nx,nx,nx))
    def add(i,j,k,c):
        h[i,j,k]=h[j,k,i]=h[k,i,j]=c
        h[i,k,j]=h[j,i,k]=h[k,j,i]=-c
    # h is the coefficient of the 3-form wedged on the right with dz
    add(2,3,4,-l);add(0,3,4,l*dx);add(1,2,4,-l*dy);add(2,3,5,l*dw)
    add(0,3,5,base.Q*2/3/(X*V*W*Z)-l*dx*dw)
    add(1,2,5,base.Q*2/3/(Y*U*W*Z)+l*dy*dw)
    add(0,1,4,base.Q*79966/(X*Y*F*Z)-l*dx*dy)
    out=[-h]
    for i in range(4):
        h=np.zeros((nx,nx,nx)); add(*[j for j in range(4) if j!=i],(-1.)**i);out.append(h)
    return 4*F/(X*Y),np.stack(out)
def conn(a):
    # Variables X=(K^-5/6, grad L * K^-1/3). C[i,j,k] is [e_i,e_j]^k.
    c=np.zeros((5,nx,nx,nx));c[0,0,1,4]=-a
    for i in range(4):
        for j in range(nx):c[1+i,i,j,j]=-1/3 if j<4 else 1/6
    c=c-c.swapaxes(1,2)
    w=.5*(c-c.transpose(0,3,1,2)+c.transpose(0,2,3,1))
    w=w.swapaxes(2,3)
    assert np.allclose(w,-w.swapaxes(2,3)) and np.allclose(w.swapaxes(2,3)-w.transpose(0,3,1,2),c)
    return c,w
def tensors(y):
    a,h=forms(y);c,w=conn(a);out=[]
    # coefficients of X0^2, X0 Xi, Xi Xj, K^-2/3 d_i d_j log K
    for cat,i,j in keys:
        d=np.zeros((nx,5));p=np.zeros((5,5))
        if cat=='H':
            d[i-1,j]=d[j-1,i]=1
        else:
            p[i,j]=p[j,i]=1
            d[:4,:]=-p[1:,:]/3;d[:4,0]=-5*p[1:,0]/6
        u=np.einsum('ip,pjab->ijab',d,w)
        v=np.einsum('piak,pq,qjkb->ijab',w,p,w,optimize=True)
        r=u+v-(u+v).swapaxes(0,1)-np.einsum('pijk,pq,qkab->ijab',c,p,w,optimize=True)
        assert np.max(abs(r-r.transpose(2,3,0,1)))<1.e-12
        # Check every monomial against the contracted Gauss formula.
        R=np.einsum('ijij',r)
        expect=(-.5*a*a if cat=='P' and i==j==0 else -.5 if cat=='P' and i==j else 0.)
        assert abs(R-expect)<1.e-13
        f=np.einsum('piad,pq,qdbc->iabc',w,p,h,optimize=True)
        dh=np.einsum('ip,pabc->iabc',d,h)+f+f.transpose(0,3,1,2)+f.transpose(0,2,3,1)
        ric=np.einsum('idib->bd',r)
        hh=.5*np.einsum('paij,pq,qbij->ab',h,p,h,optimize=True)
        out.append((r.ravel(),dh.ravel()/np.sqrt(6),ric.ravel(),hh.ravel()))
    gs=[]
    for k in [0,1]:
        A=np.array([v[k] for v in out]);gs.append(A@A.T)
    r0,b0,_,g,f,Z,unit=bg(y)
    assert np.allclose([x[0,0]/a**4 for x in gs],[terms(y)[k]*Z/unit/a**4 for k in ['W Riem2','W dH2']])
    # Independent pure-profile expression at an arbitrary point (K=1 in units at the point).
    rng=np.random.default_rng(93);g=rng.normal(size=(4,1));M=rng.normal(size=(4,4));M=(M+M.T)/2
    P=g@g.T;u=np.trace(P);S=-M/3+P/9-np.eye(4)*u/18;T=M/6-5*P/36+np.eye(4)*u/18
    dh=M-2*P/3+np.eye(4)*u/3
    b=np.array([0. if i==0 else (P if kind=='P' else M)[i-1,j-1] for kind,i,j in keys])
    assert np.allclose([b@z@b for z in gs],[8*np.sum(S*S)+4*np.trace(S)**2+24*np.sum(T*T)+60*u*u/6**4,np.sum(dh*dh)],rtol=1e-13)
    rmat=np.array([v[2] for v in out]);hmat=np.array([v[3] for v in out])
    mix=np.einsum('ia,ja->ij',rmat,hmat);gs.append((mix+mix.T)/2)
    assert abs(gs[-1][0,0]-(r0*b0).sum())<1.e-12*a**4
    return gs
keys=[('P',i,j) for i in range(5) for j in range(i,5)]+[('H',i,j) for i in range(1,5) for j in range(i,5)]
def extra(y,K,dl,dd,wt):
    # Subtract the pure array analytically, to avoid subtracting large rounded numbers.
    G=tensors(y);x=[K**(-5/6),*[v*K**(-1/3) for v in dl]]
    def value(cat,i,j):return x[i]*x[j] if cat=='P' else K**(-2/3)*dd[max(i,j)-1,min(i,j)-1]
    out=np.zeros(3);wt=wt*K**(1/3)
    def parity(k):return tuple((k[1:]).count(i)%2 for i in range(1,5))
    for a,k in enumerate(keys):
        for b in range(a+1):
            l=keys[b]
            if not (0 in k or 0 in l) or parity(k)!=parity(l):continue
            out+=(1 if a==b else 2)*np.array([g[a,b] for g in G])*np.sum(wt*value(*k)*value(*l))
    return out
