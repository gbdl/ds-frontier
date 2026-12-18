"""Taylor terms of the repeated HW reflection in a translated image.
Each row is a coefficient, not a resummation at high momentum."""
from winding_terms import *
from numpy.polynomial import Polynomial as Poly
@lru_cache(None)
def P(k):
    if k==0:return Poly([0,1])
    x=Poly([0,1]);p=P(k-1)
    return (9+k)*x*p-(1-x*x)*p.deriv()
def delta(y,cut,r,j):
    # r insertions of +H p^3 and j insertions of -2c p^7, c=1, H=pi/4.
    vec,L2,m,unit=images(y,cut); a=vec[:,-1];Z=geom(y)[0][-1]
    x=a/np.sqrt(L2);N=2*a/Z;k=3*r+7*j
    return -unit*mult11*np.sum(m*L2**(-(11+k)/2)*P(k)(x)/x
              *(2*N*pi/4)**r*(-4*N)**j/math.factorial(r)/math.factorial(j))
def grad(f,y):
    return np.array([f(y+v*1.e-20j).imag*1.e20 for v in np.eye(10)])
def run(cut,sign=1):
    m,s,H,V,B,t,k=ref(cut)
    terms=[(1,0),(2,0),(0,1),(3,0),(1,1),(0,2)]
    print('cut',cut,'B',B,'sign of cubic',sign)
    for r,j in terms:
        if (r,j) in [(1,0),(0,1)]:
            for y in (m,s):assert abs(delta(y,cut,r,j)/spectral(y,cut,3*r+7*j)[0]/((pi/4)**r*(-2)**j)-1)<2.e-10
        print(r,j,sign**r*(delta(s,cut,r,j)-delta(m,cut,r,j))/B)
    def f(y,r=1):return delta(y,cut,r,0)
    def shift(y):
        g=grad(f,y);return -.5*g@np.linalg.solve(hess(lambda x:get(x,{},1,cut),y),g)
    print('endpoint motion, at cubic squared order',(shift(s)-shift(m))/B)
    for R in [1,2,3]:
        def f1(y):
            v,g=get(y,{},1,cut); extra=lambda x:sum(sign**r*delta(x,cut,r,0) for r in range(1,R+1))
            return v+extra(y),g+grad(extra,y)
        mm=stationary(f1,m);ss=stationary(f1,s)
        assert np.linalg.eigvalsh(hess(f1,mm))[0]>0 and (np.linalg.eigvalsh(hess(f1,ss))<0).sum()==1
        print('re-solved through r=',R,'fractional change',(f1(ss)[0]-f1(mm)[0])/B-1,
              '7th order coeff linear with and without 3x7',*[sum(sign**r*(delta(ss,cut,r,1)-delta(mm,cut,r,1))/B for r in range(p+1)) for p in (1,0)])
if __name__=='__main__':
    for cut in (1450,2200):
        for sign in (1,-1):run(cut,sign)
