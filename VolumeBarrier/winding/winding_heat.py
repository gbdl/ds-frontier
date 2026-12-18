"""One wall curvature insertion, directly in the manuscript's proper-time sum.
Run with Python, NumPy and SciPy. Units ell_11=1. The only inputs from response
are the leading geometries, image lattice, field coordinates and units. The
reflection result is used for comparison AFTER doing the proper-time integral.
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import response as r
import numpy as np
from math import gamma,comb,factorial,pi
from scipy.special import eval_genlaguerre
from scipy.integrate import quad

def heat(y,cut,Mw=.50):
    (X,Y,U,V,F,W,Z),(_,_,dw),units=r.geom(y)
    u,v,t,s,n,mult=r.wind(cut)      # includes Gamma(11/2)/(2*pi**5.5), species and units
    b2=(U*u)**2+(V*v)**2+(F*t+dw*W*s)**2+(W*s)**2
    a2=(n*Z)**2
    R2=a2+b2
    f=b2/R2
    # (-Delta_b)^4 K = 24/s_proper^4 L_4^4(b^2/(4s_proper)) K
    # x=R^2/(4s_proper) leaves the integral of x^(15/2) e^-x L_4^4(f x).
    coeff=[(-1)**k*comb(8,4-k)/factorial(k)*gamma(8.5+k) for k in range(5)]
    I=np.polynomial.polynomial.polyval(f,coeff)
    for i in (np.argmin(R2),np.argmax(f),np.argmin(f)):
        val,err=quad(lambda x:x**7.5*np.exp(-x)*eval_genlaguerre(4,4,f[i]*x),0,np.inf,epsabs=1.e-9,epsrel=1.e-11)
        assert abs(I[i]-val)<1.e-7*max(1,abs(val)),(I[i],val,err)
    lead=mult*units*R2**(-5.5)     # magnitude of each leading contribution
    # 8/Z = wall area/volume times doubling of the even kernel on the boundary.
    # J/lead_kernel, J=integral ds (-Delta_b)^4 K, strips common Gamma(11/2)/(2 pi^(11/2)).
    J_over_lead=24*4**4*I/(2*gamma(5.5)*R2**3)
    insertion_per_cw=lead*8/(Z*Mw**7)*J_over_lead
    return -lead.sum(),insertion_per_cw.sum()

def check(cut,Mw=.50):
    m,s,_,V,B,_,_=r.ref(cut)
    print('image cutoff',cut,'Mw',Mw,'B0',B)
    d=[]
    for label,y in [('minimum',m),('saddle',s)]:
        E,dE=heat(y,cut,Mw)
        phase=-2/Mw**7*r.spectral(y,cut,7)[0]
        assert abs(dE/phase-1)<1.e-10,(dE,phase)
        print(label,'V_Cas, dV_Cas/dc_w, fractional, phase check:',E,dE,dE/E,phase)
        d.append(dE)
    print('fractional barrier derivative per c_w:',(d[1]-d[0])/B)
if __name__=='__main__':
    for cut in [1450,2200]:check(cut)
