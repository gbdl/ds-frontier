"""Normalized KK susceptibilities in the principal (flat gradient) operator.
q is tangential proper momentum. Distinguish these from full interacting eigenvalues.
"""
from model import pi,L0,base,wall4,np,D
X,Y,U,V,F,W,Z=L0
P=.12
def sigma(q,n=7,parity=0,edge=P):
    q=np.asarray(q)
    # Divide a boundary quadratic form by the exact free gradient energy.
    # The signed normal indices encode the sqrt(2) at the wall for n>0 cosines.
    if edge==np.inf:
        return q**n*(1/np.tanh(q*Z/4) if parity==0 else np.tanh(q*Z/4))
    m=np.arange(-4,5);m=m[m%2==parity]
    p2=q[...,None]**2+(2*pi*m/Z)**2
    return 4/Z*q**(n+1)*np.where(p2<=edge**2+1e-16,1/p2,0).sum(-1)
def scan(n=7):
    best=(0,)
    for par in [0,1]:
        for m in range(par,4,2):
            # In each interval each summand increases. Evaluate just inside an edge.
            q=np.sqrt(P*P-(2*pi*m/Z)**2)
            v=sigma(q,n,par)
            best=max(best,(v,par,m,q))
    return best
def relax(mu,sgn,ngrid=1000):
    # Scalar K-channel test, holding tangential momentum fixed. At each q
    # E=sum_m (q²+kz²)|eta_m|²/4 + lambda(q)|K_wall+sum eta_m|²/4.
    # Solve the rank-one problem exactly. Wave tadpoles AND quadratic term
    # come from the same operator. Measures include both walls in the cover.
    C=32*base.Q/(X*Y*U*V*Z)
    # Integrate continuum x,y jointly using radial tangential q. Split at
    # all even normal cut edges. Keep the full matched source at higher q.
    nodes,weights=np.polynomial.legendre.leggauss(32)
    e=0.;shift=0.;energy_high=0.;born=0.;jx2=0.;y2=0.;ybound=0.
    for u in range(0,10):
      for v in range(0,10):
        q0=4*pi*np.hypot(u/U,v/V)
        if q0>.8:continue
        edges=np.unique([q0]+[q for q in [np.sqrt(P**2-(4*pi/Z)**2),P,mu,.3, .9] if q>q0])
        for l,h in zip(edges[:-1],edges[1:]):
            q=l+(h-l)*(nodes+1)/2
            wt=X*Y/(8*pi)*(2 if u else 1)*(2 if v else 1)*q*weights*(h-l)/2
            K=C/q**2*(q*Z/4)/np.sinh(q*Z/4)
            lam=sgn*(4/Z)*q**8/mu**7
            ratio=sgn*sigma(q)/mu**7
            const=wt*lam*K*K/(4*D)
            e+=const.sum();energy_high+=const[q>mu].sum()
            if 1+ratio.min()>0:
                shift+=(-const*ratio/(1+ratio)).sum()
                born+=(-const*ratio).sum()
                # Gradient norm squared of the mode shift, in physical lengths.
                y2+=np.sum(wt*K*K*lam*ratio/(1+ratio)**2)
                jx2+=np.sum(wt*K*K*lam*ratio)
            else: shift=y2=np.nan
    return np.array([e,energy_high/e,shift,born,np.sqrt(y2/D),.5*np.sqrt(jx2/D)])
def source_kernel():
    # At a source, in a fixed half-period parity class, the trace of the
    # free first-derivative evaluation Gram matrix is N/cell volume.
    # For the tide the trace is sum |p|²/cell volume. Exact row sums in x.
    from itertools import product
    best=np.zeros(2)
    dx,dy=.0000000883047,.00000994631
    for bits in product(range(2),repeat=5):
        sx,sy,su,sv,sz=bits
        count=power=0.
        for a,b,c in product(*[range(-5+(s+1)%2,6,2) for s in [su,sv,sz]]):
            short=(2*pi)**2*((a/U)**2+(b/V)**2+(c/Z)**2)
            if short>P**2:continue
            y0=b*(-.5+dy*Y/V)
            n=np.arange(-170+sy,172,2)
            rest=short+(2*pi/Y*(n-y0))**2
            rest=rest[rest<P**2]
            x0=a*(.5+dx*X/U)
            w=X/(2*pi)*np.sqrt(P**2-rest)
            lo=np.ceil((x0-sx-w)/2);hi=np.floor((x0-sx+w)/2);N=hi-lo+1
            count+=N.sum();power+=(N*(rest+(2*pi/X)**2*((lo+hi+sx-x0)**2+(N*N-1)/3))).sum()
        best=np.maximum(best,[count,power])
    return best/(X*Y*U*V*Z/32)
if __name__=='__main__':
    for n in [3,5,7,9]:
        s=scan(n);print('order, maximum, parity, z edge, q, critical mu for unit coupling',n,s,s[0]**(1/n))
    gram=source_kernel();print('point derivative/second derivative sampling traces',gram)
    for m in [.4,.3,.25,.2,.18,.15,.12,.11,.10]:
        print('mu, finite and continuum-wall stiffness fraction lost at q=.12 (continuum includes general normal modes), OM5 proxies',m,
              scan()[0]/m**7,sigma(P,edge=np.inf)/m**7,2*base.Q*gram/np.array([m**2,m**4]))
        print('wall K, fraction above mu, relaxation, Born relaxation, step/sqrt(D), j',relax(m,-1))
