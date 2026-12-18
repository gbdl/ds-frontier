"""Additional checks on low-order channels. See notes for normalization."""
from gauge_terms import *
import waves
def KK():
    print('Flat TT wall gradient form, p<=.12, largest change per unit wall c')
    for n in [1,3,5,7,9]:
        sig,*rest=waves.scan(n)
        print(n+1,2*sig,'inverse',1/(2*sig),'edge',rest,'at M_kappa',2*sig*((2*pi)**8/2)**(n/9))
    print('OM5 first and second derivative sampling, per symmetry-compatible reduced coefficient in common action units')
    print(4*waves.source_kernel()) # each fixed plane counted twice on smooth cover
    print('F^4 charged YM direct fractional change',2*(2/3)*(2*pi/(L0[0]*L0[2]))**2/(2*pi))
def throat(y):
    # Riem^4/4 matched exterior response to constant traceless applied tide.
    (X,Y,U,V,F,W,Z),_,unit=geom(y)
    rho=16*base.Q/(X*Y*U*V*Z)
    c=16/7*36*pi*pi*(8*pi**2/3)/(base.Q/2)
    return unit*rho*tide2(U,V,Z,18)*c
def local_checks():
    m,s,H,V,B,t,k=ref(2200)
    for r in [7.,16.]:print('exterior (Riem^2)^2/4 on incident tide, r_match',r,(throat(s)-throat(m))/r**5/B)
    for y in (m,s):
        (X,Y,U,V,F,W,Z),_,unit=geom(y)
        print('wall profile <|D^j K|^2> rms at two summation orders')
        for j in (2,3,4):
            z1,z2=[np.sqrt(profile(y,j,n)) for n in (7,12)]
            print(j,z1,z2,z2/z1-1)
            assert abs(z2/z1-1)<1e-7
        for n in [10,18,32]:print('tidal image cutoff',n,tide2(U,V,Z,n))
    # for a common change of all length scales, direct bulk and wall rows have known weights
    for n,(e,g) in valgrad(m).items():
        if n in ('B (Riem2)^2','B t8t8 reference','W Riem2','W F2 squared','W Riem box^2 Riem','P mismatch','P tide2'):
            a={'B':15,'W':12,'P':12}[n[0]]+{'W F2 squared':4,'W Riem box^2 Riem':4,'P tide2':10}.get(n,0)
            assert abs(g@np.linalg.solve(T,np.r_[np.ones(7),np.zeros(3)])/e+a)<1.e-8,n
    # BPS null pairing on a single tangential Fourier mode
    assert abs((6*(-1/3)**2+3*(2/3)**2)+2*(-1))<1e-14
if __name__=='__main__':
    KK();local_checks()
