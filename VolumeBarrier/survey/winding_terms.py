"""Flat, straight translations only. A tensor-norm bound and a finite bulk
four-point insertion. All quantities in ell_11 units. See Calculation.md.
"""
from local_terms import *
from scipy.special import poch
kap=(2*pi)**8/2
mult11=256*kap*math.gamma(5.5)/(2*pi**5.5)
def images(y,cut):
    (X,Y,U,V,F,W,Z),(dx,dy,dw),unit=geom(y)
    u,v,t,s,n,m=wind(cut); H=W*s
    vec=np.stack([U*u,V*v,F*t+dw*H,H,Z*n],axis=1)
    L2=(vec**2).sum(1)
    return vec,L2,m/mult11,unit
def deriv_ratio(n,dim=11):
    # Frobenius norm of the rank n derivative tensor, relative to G/L^n
    return np.sqrt(2.**n*poch((dim-2)/2,n)*poch(dim-2,n))
def weights(y,cut,n):
    vec,L2,m,unit=images(y,cut)
    return unit*mult11*deriv_ratio(n)/18*np.sum(m*L2**(-(9+n)/2))
def moments4(y,cut):
    # Sum signed fourth derivatives of the 11D Green function over all
    # Scherk-Schwarz translations. Return squared Frobenius norm.
    vec,L2,m,unit=images(y,cut);v=vec/np.sqrt(L2[:,None])
    w=m*L2**(-6.5)*math.gamma(4.5)/(4*pi**5.5)
    # Independent sign flips of u,v,z, and simultaneous reversal of f,w.
    # Evaluate tensor from its fully symmetric components and multiplicities.
    val=0.
    for I in itertools.combinations_with_replacement(range(11),4):
        if any(I.count(k)%2 for k in (0,1,4)) or (I.count(2)+I.count(3))%2:continue
        # Group equivalent zero-coordinate patterns to avoid excessive work if needed.
        d0=sum(int(I[0]==I[j] and I[[k for k in (1,2,3) if k!=j][0]]==I[[k for k in (1,2,3) if k!=j][1]]) for j in [1,2,3])
        z=99*d0*w.sum()
        for i,j in itertools.combinations(range(4),2):
            if I[i]!=I[j]:continue
            a,b=[I[k] for k in range(4) if k!=i and k!=j]
            if b<5:z-=1287*(w*v[:,a]*v[:,b]).sum()
        if I[3]<5:z+=19305*(w*v[:,I[0]]*v[:,I[1]]*v[:,I[2]]*v[:,I[3]]).sum()
        val+=24/math.prod(math.factorial(I.count(k)) for k in set(I))*z*z
    return val
def forward(y,cut):
    # V=-1/8 times the sewn tree vertex, s^4=16(k.p)^4. Each twisted trace gives 256.
    unit=geom(y)[-1]
    return -2*(pi*pi/96)*(256*kap)**2*unit*moments4(y,cut)
def forward_direct(y,cut):
    # Explicit signed image list, independent contraction via Gegenbauer addition theorem.
    (X,Y,U,V,F,W,Z),(_,_,dw),unit=geom(y)
    u,v,t,s,n=base.images(cut); H=W*s
    vec=np.stack([u*U,v*V,t*F+dw*H,H,n*Z],axis=1)
    vec=np.concatenate([vec*np.array([a,b,1,1,c]) for a,b,c in itertools.product([-1,1],repeat=3)])
    L=np.linalg.norm(vec,axis=1);v=vec/L[:,None]
    from scipy.special import eval_gegenbauer
    # Factor 2 from simultaneous (s,t) inversion; even total order.
    w=2*L**-13*math.gamma(4.5)/(4*pi**5.5)
    res=0.
    for i in range(0,len(w),32):
        x=np.einsum('ia,ja->ij',v[i:i+32],v)
        res+=np.einsum('i,ij,j->',w[i:i+32],eval_gegenbauer(4,4.5,x),w)
    return -2*(pi*pi/96)*(256*kap)**2*unit*res*deriv_ratio(4)**2/eval_gegenbauer(4,4.5,1.)
def scales(y):
    (X,Y,U,V,F,W,Z),_,_=geom(y);q=base.Q
    rho=16*q/(X*Y*U*V*Z)
    return dict(b=1.,w=16/Z,p=2*rho/q,R=3.e-13,H=4.e-7,F=3.e-8)
def envelope(cut=1450):
    m,s,_,_,B,_,_=ref(cut)
    for k in [0,2,4,6,8]:
        for loc in 'bwp':
            print('tensor norm',k,loc,sum(scales(y)[loc]*weights(y,cut,k) for y in [m,s])/B)
    print('two translated loops with local bulk supervertex',*(forward(y,cut) for y in [m,s]),(forward(s,cut)-forward(m,cut))/B)
if __name__=='__main__':
    assert abs(forward_direct(z,350)/forward(z,350)-1)<1e-10
    for cut in [1450,2200]:envelope(cut)
