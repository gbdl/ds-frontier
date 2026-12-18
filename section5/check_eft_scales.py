"""Characteristic sizes entering the *estimates*, not exact Wilson coefficients."""
from math import sqrt,pi,exp,hypot
import numpy as np
from scipy.integrate import quad
from scipy.special import kv
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_sources import count_density, INCIDENT_TIDE
import check_warp_overlap as g


def derivative(j,L,c,Z):
    """Tangential derivative at the wall. Units of momentum are 4/Z.
    In x or y each level set of this radial weight has <=2 intervals.
    Allow two axis maxima plus the continuous integrals. In the axis
    error term replace the profile by its decreasing upper envelope.
    """
    k=4/Z
    x,y,u,v=4*pi/(k*np.array(L[:4]))
    def w(r):
        return (r**(j-1)/np.sinh(r))**2 if r else 0.
    from scipy.optimize import brentq
    peak=brentq(lambda r:r/np.tanh(r)-(j-1),.01,10.)
    def row(h):
        arc=2*quad(lambda s:w(max(peak,hypot(h,s))),0,80)[0]
        disk=2*pi*quad(lambda s:s*w(s),h,100)[0]
        return 4*w(max(peak,h))+2*(1/x+1/y)*arc+disk/(x*y)
    val=sum((1 if a==0 else 2)*(1 if b==0 else 2)*row(hypot(a*u,b*v))
            for a in range(1+int(40/u)) for b in range(1+int(40/v)))
    n=np.arange(40.,180.)
    # Box count on the remaining unit-width shells, double the tail.
    val+=2*sum(np.prod([1+2*(n+1)/q for q in (x,y,u,v)],axis=0)
               *(3*n**(j-1)*np.exp(-n))**2)
    # Small pure-x fit correction estimated separately in Classical note 6.
    return 1.01*c*k**(j-2)*sqrt(val)

def run():
    D=1.479e-17
    L,c,*_=g.geometry_bounds(g.neighborhood_axes(g.winding_list()))
    W=4/187
    H={3:pi/4,7:.50**-7}
    T={j: derivative(j,L,c,187.) for j in (3,4,7)}
    T[2]=1.5e-10
    print('[Calculated here] Wall derivative rms scales for orders 3, 4, 7:',*[T[j] for j in (3,4,7)])
    print('[Estimated by EFT] Use cubic and seventh-order phases and metric/form factors 6,4.')
    V=sum(1e6*W*h*T[(j+1)//2]**2/(4*D) for j,h in H.items())
    arm=sum(1e3*W*h*T[j]*(6*sqrt(2)/4+4/2)/sqrt(D) for j,h in H.items())
    print('[Calculated here] Wall phase ppm per invariant, slopes long and short:',V,sqrt(7)*arm,sqrt(23)*arm)
    assert 2*V<25 and sqrt(7)*arm<1. and sqrt(23)*arm<1.26
    print(f'[Estimated by EFT] Incident flux and tide, after self subtraction: 5e-7 and {INCIDENT_TIDE:g}.')
    om=.5*c*(10*(5e-7)**2+24*INCIDENT_TIDE**2)*1e6/D
    h=g.Q/2*sqrt(3.12e-8*count_density(.36))*25*(10*3.5+24*.12*.36*8)
    print('[Calculated here] OM5 example in ppm, doubling both amplitudes, short cost:',om,4*om,h)
    assert 4*om<4 and h<.06
    # IR tail densities relative to D at the start of the integral.
    # Worst average bulk density and local wall density, with mass offsets.
    ir=0.
    for t,G,eps in [(4e5,1e-5,1e-8),(2.35e6,3.5e-7,3.5e-8)]:
        ir += G*1e6*quad(lambda x:exp(eps*t*x)/x**3,1.,2.5e7/t)[0]
    print('[Calculated here] IR illustration with EFT heat densities, ppm:',ir)
    assert ir < 7.
    K=(2*pi)**8/2
    m=.45
    massive=65536*K*(m/(2*pi*87))**5.5*kv(5.5,m*87)/D*1e6
    print('[Calculated here] Massive winding example, ppm:',massive)
    assert massive<1.
    for E in (.12,.20):
        print('[Calculated here] Cubic wall phase, kinetic scale at',E,W*H[3]*(sqrt(7)*8)**2*E**2/4)
    print('[Calculated here] Coupled short cost lower estimate:',.845-.014)
    assert .845-.014>.83
    print('[Estimated by EFT] High tangential momentum fraction 1/3, relative increase 60%.')
    risk=sqrt(1+(1.6**2-1)/9)-1
    print('[Calculated here] Relative change in the joint amplitude:',risk)
    print('Extra inverse response for a 0.35 loss from 0.83:',.83/(.83-.35)-1)

if __name__=='__main__':
    run()
