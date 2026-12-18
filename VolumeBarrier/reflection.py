"""Euclidean reflected propagator example, matching h7=-mu^-7.
R=(1-x)/(1+x), x=(q/mu)^7. Resum the wall reflections on each of
the same translated winding paths. This is a model form factor.
"""
from model import *
from scipy.special import jv,j0,j1
@lru_cache(None)
def radial(order):
    x,w=np.polynomial.legendre.leggauss(order)
    t=42*(x+1)
    return t,42*w*np.exp(-t)*t**9/945
def reflected(y,mu,cut=450,order=280,mode='full',matched=False):
    (X,Y,U,V,F,W,Z),(dx,dy,dw),factor=geom(y)
    a,b,t,s,n,mult=[h[:,None] for h in wind(cut)]
    A,B,C,H,N=U*a,V*b,F*t,W*s,Z*n
    k=C+dw*H;b2=A*A+B*B+k*k+H*H
    t,w=radial(order);v=t*np.sqrt(b2)/N;q=t/N
    # delta(iq)= -i h3 q^3 + i |h7|q^7. Euclidean impedance x
    # matches both low-energy coefficients (and no fifth power).
    x=(q/mu)**7;xp=7*x
    if matched:
        a3=pi/4*q**3;x-=a3;xp-=3*a3
    r=(1-x)/(1+x)
    count=2*n
    dr=2*xp/(1+x)**2
    if mode=='first':
        amp=-2*x*count;da=2*xp*count
    else:
        amp=r**count-1;da=count*r**(count-1)*dr
    norm=-factor*mult*w/N**11
    lo=v<3.
    a,b=j0(v),j1(v)
    for l in range(1,5): a,b=b,(2*l/v)*b-a
    a[lo]=jv(4,v[lo]);b[lo]=jv(5,v[lo])
    ker=a/v**4
    dg=-b/v**3
    v0=(norm*amp*ker).sum()
    g=np.full(10,-v0);g[7:]=0
    drad=(norm*amp*dg).sum(1,keepdims=True)
    g[6]+= -11*v0-drad.sum()+(norm*da*ker).sum()
    for i,h in zip((2,3,4,5,9),(A*A,B*B,k*C,H*(H+dw*k),k*H)):
        g[i]+=(drad*h/b2).sum()
    return v0,T.T@g
if __name__=='__main__':
    for mu in [.3,.2,.15,.12,.10,.08,.06]:
        pol=-spectral(z,1150,7)[0]/mu**7
        print(mu,pol,[(cut,reflected(z,mu,cut,n,'first')[0]/pol,reflected(z,mu,cut,n)[0]/pol) for cut,n in [(450,280),(600,340),(800,440),(1050,550)]],flush=True)

def readjusted_wall(y,mu,n=9):
    """Positive a=q^8/mu^7, exact normal Green function in the scalar model.
    The rms source spectrum is that of K*. Integrate x,y as a continuum.
    """
    (X,Y,U,V,F,W,Z),_,factor=geom(y)
    u,v,w,h,t=quad(n)
    p=4*pi*np.sqrt((u/U)**2+(v/V)**2)+h/2
    C=32*base.Q/(X*Y*U*V*Z)
    I=w*t/2*p**5*(p*Z/4/np.sinh(p*Z/4))**2/(1+(p/mu)**7/np.tanh(p*Z/4))
    return factor/Z/mu**7*C*C*X*Y/(8*pi)*I.sum()
