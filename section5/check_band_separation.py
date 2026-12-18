"""Off-band estimates at radius 16 for the neutral scalar chart. Classical.md."""
from math import pi, sqrt, hypot, exp
import numpy as np
import check_warp_overlap as g


def alias(L, P=.085):
    # An even source transfers momenta only within a single parity class.
    # Apply the two-axis count of check_norm_inputs with doubled pitches.
    x,y,u,v,z=2*pi/np.asarray(L)
    n=np.arange(-5,6)
    assert 5*min(u,v,z)>P
    upper=0.
    from itertools import product
    for a,b,d in product(range(2),repeat=3):
        C=np.sqrt(((2*n[:,None,None]+a)*u)**2+((2*n[None,:,None]+b)*v)**2
                  +((2*n[None,None,:]+d)*z)**2)
        C=C[(C>0)&(C<=P)]
        count=np.sum(1/C**2+(1/x+1/y)*np.arccos(C/P)/C
                     +pi/(2*x*y)*np.log(P/C))
        if not (a or b or d):
            # Unshifted x,y. The odd pure-x row has the larger inverse sum.
            q=y*np.arange(1,int(P/y)+1)
            count+=pi**2/(4*x*x)+2*np.sum(1/q**2+pi/(2*x*q))
        upper=max(upper,count)
    return sqrt(upper)


def heat(L,lower,c,t0,radius=16):
    # The periodic kernel is largest at the origin. Sum in real space.
    # Shifted Gaussian sums never exceed unshifted ones.
    cap=g.Q*15/(8*pi*pi*radius**5)
    def kernel(t):
        # exp[-n^2 L^2/(16t)]; log_theta uses exp[-(4 pi n/L)^2 t].
        return g.Q/(4*pi*t)**2.5*np.exp(sum(
            g.log_theta(16*pi/l,1/t) for l in lower))
    # Project each regulated ball to the xy disk. At most one disk is
    # near the heat-kernel center. Its Gaussian mass is greatest at zero.
    remote=exp(-(min(lower[:2])/4-radius)**2/(4*t0))
    def maximum(t):
        disk=-np.expm1(-radius**2/(4*t))+remote
        return np.minimum(cap*disk,kernel(t))
    sh=cap+g.upper_integral(maximum,1,t0)
    # The short-time potential has oscillation <= sh, Laplacian >= -kernel(t0).
    rho=kernel(np.array([t0]))[0]
    return sh,rho


def run(L,lower,c,hx,a,C,kmax):
    sh,rho=heat(L,lower,c,6000)
    # Bound the derivative of the remaining heat evolution by summing
    # |p| exp(-t p^2) <= exp(-t p^2/2)/sqrt(e t).
    def heat_sum(t):
        return c*np.expm1(sum(g.log_theta(l,t/2) for l in L))/np.sqrt(np.e*t)
    gap2=(4*pi/L[0])**2/2
    end=45/gap2
    grad=g.upper_integral(heat_sum,6000,end)+heat_sum(end)/gap2
    fitgrad=hypot(a,a+C)*C*hx*kmax/2
    def higher(q):
        return sh+sqrt(sh**2+sh*rho/q**2)+(grad+fitgrad)/q
    mid=higher(.085)
    high=higher(.12)
    sh2,_=heat(L,lower,c,3200)
    rms=sqrt(c*sh2/(1-exp(-.035**2*3200)))+fitgrad
    point=alias(L)
    print('Band separation: heat oscillation, density, tail gradient',sh,rho,grad)
    print('Band overlap above .085 and .12; low alias, high gradient',mid,high,point,rms)
    print('T multiplier (low projected high, high full)',2*sqrt(2)*hypot(mid,rms*point),2*sqrt(2)*high)
    broad,rb=heat(L,lower,c,6000,27)
    VK=broad+sqrt(broad**2+broad*rb/.011**2)+(grad+fitgrad)/.011
    print("Radius 27 gradient multiplier for fibre gap .011:", VK)
    print("Radius 16 gradient multiplier for fibre gap .011:", higher(.011))
    assert VK<.00160 and higher(.011)<.00609
    return 2*sqrt(2)*hypot(mid,rms*point),2*sqrt(2)*high


def matrix(K,H,C,hx,tilt,S,j,low,high,newton,metric,stress,bh,ph,ab,ap,aa):
    # Upper bounds on individual terms in the off-band half-Hessian.
    # S,j etc are for a unit step in the matched gradient + squares norm.
    t=sqrt(2)
    movement=hx*C
    # Changing from fitted to constant fibre forms takes at most one
    # or two fibre legs off a form. Allow both orders and both fibres.
    Rleak=2*t*tilt+1.47*t*2*movement
    Tleak=2*tilt*(S+2*t*tilt)+2*tilt**2+S*movement
    width=(K**-2-H**-2)/2
    dw=(1/K-1/H)/2
    # Bound the constant part by projecting each leg onto the other band.
    overlap=(hypot(low+Tleak,Rleak)+hypot(high+Tleak,Rleak))/2
    # e delta K/K in the second derivative of |P|^2/(4K)
    residual=.022*C*j/(2*K)
    # The coefficient P*/K of P2 varies by at most .022 C/K.
    # P2 differs from its constant-frame expression by fit and tilt.
    fit2=1.47*t*2*t*tilt+(1.47*t)**2*movement/2
    detuning=.022/K*.0175+C*fit2/2
    xx=overlap/K**2+width+(2*residual+residual**2)/K**2+detuning+metric+newton
    # The constant shape-p derivative mixing pairs disjoint momenta.
    # Pair p with T/K and with the pressure from the wrapped square.
    P=C*(1+hx)
    pressure=P*(2+C*j)/(2*K)+P**2*j/(4*K**2)
    other=pressure+2*metric+newton
    xp=(low+Tleak)/(2*K)+dw+other
    px=(high+Tleak)/(2*K)+dw+other
    pp=stress+newton
    actual=np.array([[xx,xp,bh],[px,pp,ph],[ab,ap,aa+newton]])
    used=np.array([[.070,.038,.001],[.025,.0005,.001],[.011,.0045,.014]])
    print("Matched scalar comparison at radius 16. Rows long, columns short.")
    print("Order: physical bulk, warp, wall. Estimated absolute entries:")
    print(actual)
    print("Caps used for the energy comparison:")
    print(used)
    assert np.all(actual<used)
