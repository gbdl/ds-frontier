"""Signed, illustrative operator response about the twist-four minimum.
All local momenta in inverse ell11. Dimensionless energies V/(M4^2 Dref).
No positivity bound from the uncorrected problem is used as an eigenvalue.
"""
from pathlib import Path
import numpy as np
from scipy.special import poch, gegenbauer
from scipy.optimize import root
from scipy.linalg import eigh
from functools import lru_cache
import check_minimum as base
pi=np.pi
D=base.D_REF
R=np.loadtxt(Path(__file__).with_name('scales371.txt'))
# Exclude b from numerical solve (exact evenness); check b Hessian separately.
T=R[:10,1:]
assert np.linalg.cond(T)<5000
L0=np.array([1682355.29,8276.37389,185.306608,122.617285,1243.52175,93.2368359,196.491773])
origin=np.r_[np.log(L0/base.L_REF),[.0000000883047,.00000994631,-.000603953]]
vol=T[:7].sum(0)
z=np.zeros(10)
def geom(y):
    x=origin+T@y
    return base.L_REF*np.exp(x[:7]), x[7:], np.exp(-x[:7].sum())/D
@lru_cache(None)
def wind(cut):
    w=base.images(cut)
    # compress sign orbits, only w^2 and t*w matter
    w=np.where(w[2]<0,-w,w)
    k,c=np.unique(w*np.array([[0],[0],[1],[1],[0]])+abs(w)*np.array([[1],[1],[0],[0],[1]]),axis=1,return_counts=True)
    return (*k,16*base.CAS*c)
@lru_cache(None)
def coef(p):
    # Linear phase insertion h_p p_n^p. C_(p+1)^(9/2)(cos theta) as polynomial in cos^2.
    n=(p+1)//2
    import math
    c=np.array([(-1)**(n-i)*2.**(2*i)*poch(4.5,n+i)/(math.factorial(n-i)*math.factorial(2*i)) for i in range(n+1)])
    c*=(-4)*poch(10,p)*(-1)**((p+1)//2+p+1)/c.sum()
    return c,np.polynomial.polynomial.polyder(c)
def spectral(y,cut,p=0,mass=None):
    """Value and analytic signed slope of -Casimir, a phase insertion, or
    an extra massive tower with the same net winding weight and sign as -Casimir."""
    (X,Y,U,V,F,W,Z),(dx,dy,dw),factor=geom(y)
    a,b,t,s,n,mult=wind(cut)
    A,B,C,H,N=U*a,V*b,F*t,W*s,Z*n
    k=C+dw*H; r2=A*A+B*B+k*k+H*H+N*N; c2=N*N/r2
    extra=0.
    if mass is not None:
        # 2^(1-nu) z^nu K_nu(z)/Gamma(nu), nu=11/2
        d=mass*np.sqrt(r2)
        co=np.array([1,1,4/9,1/9,1/63,1/945])
        h=np.polynomial.polynomial.polyval(d,co)
        dh=np.polynomial.polynomial.polyval(d,np.polynomial.polynomial.polyder(co))
        b0=-factor*mult*r2**(-5.5)*np.exp(-d)
        a=b0*h; aq=(-11*a+b0*d*(dh-h))/r2
    elif p:
        c,dc=coef(p)
        b0=factor*mult/Z*r2**(-.5*(10+p))
        a=b0*np.polynomial.polynomial.polyval(c2,c)
        j=2*b0*c2*np.polynomial.polynomial.polyval(c2,dc)
        aq=(-(10+p)*a-j)/r2;extra=(j-a).sum()
    else:
        a=-factor*mult*r2**(-5.5);aq=-11*a/r2
    val=a.sum();g=np.zeros(10);g[:7]=-val;g[6]+=extra
    for i,h in zip((2,3,4,5,6,9),(A*A,B*B,k*C,H*(H+dw*k),N*N,k*H)):
        g[i]+=(aq*h).sum()
    return val,T.T@g
@lru_cache(None)
def laplace(order):
    x,w=np.polynomial.legendre.leggauss(order)
    u=20*(x+1)
    return u,20*w*np.exp(-u)
def softened(y,mu,cut=580,order=96):
    # Multiply the Euclidean one-insertion kernel by 1/(1+q^2/mu^2).
    # Laplace cosine representation shifts the normal winding distance
    # to N+i*u/mu inside the Fourier transform, NOT in the 1/Z prefactor.
    (X,Y,U,V,F,W,Z),(dx,dy,dw),factor=geom(y)
    a,b,t,s,n,mult=[h[:,None] for h in wind(cut)]
    A,B,C,H,N=U*a,V*b,F*t,W*s,Z*n
    u,w=laplace(order);S=N+1j*u/mu
    k=C+dw*H;r2=A*A+B*B+k*k+H*H+S*S;c2=S*S/r2
    c,dc=coef(7)
    b0=w*factor*mult/Z*r2**(-8.5)
    a=b0*np.polynomial.polynomial.polyval(c2,c)
    j=2*b0*c2*np.polynomial.polynomial.polyval(c2,dc)
    aq=(-17*a-j)/r2
    val=a.sum();g=np.full(10,-val);g[7:]=0.
    g[6]+=(j*N/S-a).sum()
    for i,h in zip((2,3,4,5,6,9),(A*A,B*B,k*C,H*(H+dw*k),S*N,k*H)):
        g[i]+=(aq*h).sum()
    return val.real,T.T@g.real
# Matched monopole subtracted. Leading short image lattice on u,v,z.
# Hessian of -pi/r^3. x,y treated as noncompact. Symmetry cancels off-diagonals.
@lru_cache(None)
def images3(n):
    v=np.indices((n+1,)*3).reshape(3,-1)[:,1:]
    return v*v/4, 2.**(v!=0).sum(0)
def tide2(U,V,Z,n=12):
    coords,mult=images3(n)
    r2=coords*np.array([U*U,V*V,Z*Z])[:,None]
    r=r2.sum(0); h=3*pi*mult*r**(-2.5)
    a=h.sum()
    return 2*a*a+np.sum((a-5*((r2/r)*h).sum(1))**2)
# Squared rms of four tangential derivatives of K* at the wall.
# Continuum x,y momenta, discrete u,v. A Fourier coefficient is
# -C/p^2 times (p*d/sinh(p*d)), d=Z/4. Count every sign.
@lru_cache(None)
def quad(n):
    a=np.arange(n+1)
    u,v=np.meshgrid(a,a)
    w=((u>0)+1)*((v>0)+1)
    h,t=np.polynomial.legendre.leggauss(48)
    return (u.ravel()[:,None],v.ravel()[:,None],w.ravel()[:,None],
            .5*(h+1),.5*t)
def wall4(X,Y,U,V,Z,n=9):
    u,v,w,h,t=quad(n)
    p0=4*pi*np.sqrt((u/U)**2+(v/V)**2)
    p=p0+h/2
    C=32*base.Q/(X*Y*U*V*Z)
    return C*C*X*Y/(8*pi)*np.sum(w*t/2*p**5*(p*Z/4/np.sinh(p*Z/4))**2)
labels=['tree','bulk_R4','bulk_G8','wall_F4','wall_RF2','plane_G2','plane_tide','wall_D4K','phase7','phase9','phase11','phase3','phase5','casimir']
powers=np.array([0,6,6,4,2,2,4,7,7,9,11,3,5,0])
def local(y,beta=0,select=None):
    (X,Y,U,V,F,W,Z),(dx,dy,dw),factor=geom(y)
    q=base.Q
    # The bulk flux magnitude uses -c_0 = 8.
    a=4*F/(X*Y);g=8*q/(U*V*F*Z);v=32*q/(X*Y*U*V*Z)/2
    r1=q*(2/3)/(X*V*W*Z);r2=q*(2/3)/(Y*U*W*Z);r3=q*(79966+16*beta**2)/(X*Y*F*Z)
    rest=g*g*(dx**2+dy**2+dw**2)+(r1-g*dw*dx)**2+(r2+g*dw*dy)**2+(r3-g*dx*dy)**2
    G2=rest+g*g
    B=2*pi/(X*U);Bh=2*pi*4*beta/(X*Y)
    # Symmetric trace proxy tr[(sum_ij Fij^2)^2], background Cartans V,H.
    mag=B**2*np.array([1,1,4])/9+Bh**2*np.array([1,1,0])
    Wfac=2*q/Z/(2*(2*pi)**2)
    wall=Wfac*mag.sum()
    tree=(.25*((a-g)**2+rest)+wall)
    return factor*np.array([tree, .25*(2.75*a**4)**2, .25*G2**4, Wfac*(mag*mag).sum(),
         wall*(-.5*a*a),v*G2,v*tide2(U,V,Z) if select is None or 6 in select else 0,
         wall4(X,Y,U,V,Z)/Z if select is None or 7 in select else 0])
def valuegrad_local(y,sel):
    return local(y,select=sel),np.array([local(y+1j*1e-20*row,select=sel).imag/1e-20 for row in np.eye(10)]).T
def coeffs(cs,mu,bulk_ratio=1.5):
    ms=np.ones(len(labels))*mu;ms[1:3]*=bulk_ratio
    return np.array([cs.get(k,0.) for k in labels])*ms**(-powers)
def get(y,cs,mu,cut=1150,lead=True,bulk_ratio=1.5):
    c=coeffs(cs,mu,bulk_ratio)
    if lead: c[0]+=1
    sel=set(np.nonzero(c[:8])[0]);v=0.;g=z.copy()
    if sel:
        l,d=valuegrad_local(y,sel);v+=c[:8]@l;g+=c[:8]@d
    if lead or c[-1]:
        val,gg=spectral(y,cut)
        v+=(float(lead)+c[-1])*val;g+=(float(lead)+c[-1])*gg
    for i,p in enumerate([7,9,11,3,5],8):
        if c[i]:
            val,gg=spectral(y,min(1150,cut),p);v+=c[i]*val;g+=c[i]*gg
    if 'softened' in cs:
        val,gg=softened(y,mu,cs.get('wind_cut',580),cs.get('order',96))
        v+=cs['softened']/mu**7*val;g+=cs['softened']/mu**7*gg
    if 'tilt' in cs:
        v-=mu*(vol@y);g-=mu*vol
    if 'tension' in cs:
        (X,Y,U,V,F,W,Z),_,factor=geom(y)
        b=cs['tension']*mu*factor*16*base.Q/(X*Y*U*V*Z)
        v+=b;g-=b*(T[:7].sum(0)+T[[0,1,2,3,6]].sum(0))
    if 'matched3' in cs:
        # Cubic wall reflection uses -2*c_0^wall = pi/4 at M_UV*ell_11=1.
        val,gg=spectral(y,min(1150,cut),3);v+=pi/4*val;g+=pi/4*gg
    if 'readjusted' in cs:
        from reflection import readjusted_wall as rw
        k=cs['readjusted']
        v+=k*rw(y,mu);g+=k*np.array([rw(y+1j*1e-20*row,mu).imag/1e-20 for row in np.eye(10)])
    if 'reflection' in cs:
        from reflection import reflected
        val,gg=reflected(y,mu,cs.get('rw',450),cs.get('ro',280),matched=cs.get('matched',False))
        v+=cs['reflection']*val;g+=cs['reflection']*gg
    if 'massive' in cs:
        val,gg=spectral(y,min(1150,cut),mass=mu)
        v+=cs['massive']*val;g+=cs['massive']*gg
    return v,g
def hess(fn,y,step=5.e-6):
    a=np.array([(fn(y+d)[1]-fn(y-d)[1])/(2*step) for d in np.eye(10)*step])
    return (a+a.T)/2
def stationary(fn,x):
    y=root(lambda y:fn(y)[1],x,tol=1e-9)
    # Some SciPy versions stop early when finite differences are used near
    # a stationary point. Retry with our explicit Hessian and the same seed.
    if not np.all(np.isfinite(y.fun)) or np.max(abs(y.fun)) >= 3.e-9:
        y=root(lambda z:fn(z)[1],x,jac=lambda z:hess(fn,z),tol=1e-10)
    residual=fn(y.x)[1]
    assert np.all(np.isfinite(residual)) and np.max(abs(residual))<3.e-9,(y.message,residual)
    return y.x
def valley(H):
    t=np.linalg.solve(H,vol)
    return t/(t@vol),1/(t@vol)
def beta_curv(y,cs,mu):
    c=coeffs(cs,mu);c[0]+=1
    d=.02
    return 2*(c[:8]@(local(y,d)-local(y,0)))/d**2
if __name__=='__main__':
    fn=lambda y:get(y,{},1.)
    y=stationary(fn,z)
    print(y,fn(y)[0],np.linalg.eigvalsh(hess(fn,y)),beta_curv(y,{},1.))
    print('volume tangent',valley(hess(fn,y)))
    print('tide convergence',[tide2(*L0[[2,3,6]],n=n)**.5 for n in [8,12,32]])
    print('wall fourth derivative rms',wall4(*L0[[0,1,2,3,6]])**.5)
    for p in labels[1:]+['massive']:
        print(p,get(y,{p:1},.2,lead=False)[0])
