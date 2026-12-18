"""The nonanalytic E8 piece at subtraction momentum 1/ell.
Use the radial ten-dimensional angular transform of the Poisson kernel."""
from local_terms import *
from reflection import radial
from scipy.special import jv
def integrals(y,cut,order):
    (X,Y,U,V,F,W,Z),(_,_,dw),unit=geom(y)
    u,v,t,s,n,m=wind(cut);A=n*Z;B=np.sqrt((U*u)**2+(V*v)**2+(F*t+dw*W*s)**2+(W*s)**2)
    p,w=radial(order);x0=x1=0.
    for l in range(0,len(A),40):
        ix=slice(l,l+40);q=p/A[ix,None];x=B[ix,None]*q
        # h9 half-phase continues to -4 n h9 q^9 in the image multiplier.
        wt=unit*(4*n*m/A**11)[ix,None]*w*jv(4,x)/x**4*q**9
        x0+=wt.sum();x1+=(wt*(-31*pi**4/(1680*pi))*np.log(q**2)).sum()
    return np.array([x0,x1])
if __name__=='__main__':
    m,s,_,_,B,_,_=ref(2200)
    for c,o in [(450,250),(600,360)]:
        r=(integrals(s,c,o)-integrals(m,c,o))/B
        p=(spectral(s,c,9)[0]-spectral(m,c,9)[0])/B
        print(c,o,'h9 and E8 log',r,'h9 independent',p)
        assert abs(r[0]/p-1)<.001
