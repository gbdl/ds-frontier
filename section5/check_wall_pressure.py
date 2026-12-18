"""Poisson derivatives at the wall. Absolute Fourier sums; see Classical.md."""
from math import pi,sqrt,exp
import numpy as np
from scipy.integrate import quad

def sums(L,Z,c):
    dx,dy,du,dv=4*pi/np.array(L[:4])
    scale=4/Z
    def edge(y,i,b):
        # Use x=|p|/scale, D^i h coefficient apart from c*scale^(i-2).
        if y==0: return 1.
        if y>300: return 0.
        return (2*y**(i-1)*exp(-y)/(-np.expm1(-2*y)))**b
    def summed(i,b):
        def axis(t):
            return 2*quad(lambda x:edge(np.hypot(t,x),i,b),0,80,epsabs=1e-12)[0]
        # y != 0 at u=v=0. Add pure-x row only for second derivatives.
        a=axis(0)*scale/dx if i==2 else 0.
        for n in range(1,1+int(40*scale/dy)):
            t=n*dy/scale
            a+=2*(edge(t,i,b)+axis(t)*scale/dx)
        # In the other rows allow arbitrary shifts along x,y.
        for u in range(1+int(40*scale/du)):
            for v in range(1+int(40*scale/dv)):
                if u+v==0: continue
                t=np.hypot(u*du,v*dv)/scale
                mult=2**(int(u>0)+int(v>0))
                disk=2*pi*quad(lambda x:x*edge(x,i,b),t,100,epsabs=1e-12)[0]
                a+=mult*(edge(t,i,b)+scale*(1/dx+1/dy)*axis(t)+scale**2*disk/(dx*dy))
        # Omitted region |p|/scale>=40. Cover shells with boxes. Each
        # shifted lattice count in the shell <= count in the enclosing box.
        n=np.arange(40,201,dtype=float)
        boxes=np.prod([1+2*(n+1)*scale/k for k in (dx,dy,du,dv)],axis=0)
        tail=np.sum(boxes*(3* n*np.exp(-n))**b)*2
        return c*scale**(i-2)*(a+tail)**(1/b)
    return summed(1,4/3),summed(2,2)

def run(L,Z,c,k,hx,a,C,upper):
    print("[Calculated here] Tangential derivatives of the Poisson field at the wall.")
    rough,rms=sums(L,Z,c)
    change=np.hypot(a,a+C)*C*k**2*hx
    upper("non-x gradient, fourth norm",rough,2.10e-7)
    upper("tangential Hessian, rms",rms+change,1.50e-10)
    upper("pure-x gradient before weighting",c*L[0]/4+change/(2*k),9e-8)
    p0=.993*sqrt(4*pi/(3*L[0]*L[2]))

    # Transverse and one-fibre-leg components are orthogonal. Use a
    # generous factor 1.10 for reconstruction and metric weights.
    from check_classical_action import wall_sums
    from check_stiffness import bianchi_rows
    S,j = np.linalg.norm(bianchi_rows(),axis=1)
    # Orthogonal legs of G. The transverse variation is bounded from T.
    tag=1.12*sqrt((2+j+.078*sqrt(2))**2+S*S+2**2)
    upper("flux variation per gradient unit", tag,7.)
    smooth=1.10*np.hypot((a+C+hx*C)*k,c*L[0]/4+change/(2*k))
    upper("smooth normal flux",smooth,.52e-6)
    movement=7*6.325e-9*(.00670*sqrt(36500*sqrt(7))+.007*sqrt(566000*sqrt(23)))
    upper("rough change from retained fields",movement,.8e-6)
    root_count=wall_sums(L)[0]
    print("[Estimated by EFT] Allow a further 1e-9 rms regular wall momentum through .36.")
    impulse=1e-9*sqrt(root_count)
    print("  Paying full tangential coherence costs",impulse,"in fourth norm.")
    upper("rough pressure incl. this impulse",1.10*(rough+movement+impulse),2.e-6)
    upper("smooth cap / charged gap",.52e-6/p0,.0055)
    # Relative exponent in the wall kinetic term and the change in the
    # moving connection frame allow extra margin for high-gap waves.
    assert 1.15*.52e-6<.60e-6 and 1.2*2e-6<=2.4e-6
