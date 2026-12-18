"""Part 8: transfer between radii and estimates in the displaced scalar frame."""
from math import pi, exp, sqrt, hypot
import numpy as np
import check_warp_overlap as g
import extra_mode_inputs as modes

def count(periods,P):
    x,y,u,v,z = 2*pi/periods
    n=np.arange(-16,17)
    assert 16*min(u,v,z)>P
    c=np.sqrt((n[:,None,None]*u)**2+(n[None,:,None]*v)**2+(n*z)**2)
    s=np.sqrt(P*P-c[c<=P]**2)
    return sqrt(sum(1+2*s*(1/x+1/y)+pi*s*s/(x*y)))

def transfer(B,low,high,grad):
    # eta = h7 - h16. The constant subtraction drops out of div div (b eta).
    mass=g.Q*(16**2-7**2)/14
    peak=2.5*pi*(7**-3-16**-3)
    H=3*pi*sqrt(20)/7**5    # Hessian paired with a trace-free strain
    t0,T=18.,1e12
    def differentiated(t):
        t2=2*t
        kernel=(4*pi*t2)**-2.5*np.exp(sum(g.log_theta(16*pi/l,1/t2) for l in low))
        return (2**2.5)*2/np.e/t*kernel
    tail=np.expm1(sum(g.log_theta(2*l,T) for l in high))
    E=2*B*(t0*H+mass*g.upper_integral(differentiated,t0,T)+peak*tail)
    # n^2 <= (2 E + a) n + 2 E a, a = 2 B ||psi grad eta||.
    a=2*B*grad
    n=(2*E+a+sqrt((2*E+a)**2+8*E*a))/2
    print(f"Transfer due to metric: peak {E:.9g}, gradient multiplier {n:.9g}.")
    assert n<.00034
    return E,n,peak,mass


def run():
    low=modes.LOW[[0,1,2,3,6]]
    high=modes.HIGH[[0,1,2,3,6]]
    NL,NH=[count(high,p) for p in (.12,.36)]
    f=.011
    scale=modes.SQRT_D
    Sob=sqrt(4*4/(15*pi**1.2)*np.prod(high)**.4
             *(1+1.05*np.sum((pi/(2*low))**2)/f**2))
    print(f"Band counts (square roots): {NL:.2f}, {NH:.2f}. Sobolev constant {Sob:.3f}.")
    assert NL<36500 and NH<566000 and Sob<2579
    # Actual tested radii, not the larger widths used to majorize the Hessian.
    long,short=.00670,.00700
    z=Sob*scale*(long*NL**.6+short*NH**.6)
    print(f"Displaced gradient multiplier per unit tag: {z:.9g}.")
    assert z<.00044
    amplitude=2.17e6*scale*(long+short)
    B=sqrt(2)*amplitude
    Z=1.08e-5+2.070*amplitude
    N=2.033*amplitude
    radial=modes.gradient_transfer()
    E,transfer_cost,peak,mass=transfer(B,low,high,radial[1])
    minimum=.987-N-E-peak
    maximum=1.005+N+E+4e-12
    small=exp(B)*(1+amplitude)*(1+Z)-1
    assert minimum>.96
    # Estimate the principal derivative distortion for the whole band
    # by the peak, and in the long band by its heat overlap.
    delta16=max(1-sqrt(.987-N-E), sqrt(maximum)-1)
    delta7=max(1-sqrt(minimum), sqrt(maximum)-1)
    smooth=(.1042*2*pi/low[0])/f
    receipts=[]
    for i,(rv,vk,wcap,vcap,gcap,lcap) in enumerate(zip(
        radial,(.0082,.0137),(.014,.021),(.041,.060),(.017,.024),(.986,.978))):
        V=.00160+rv+2.033*z+transfer_cost
        defect=delta7 if i else delta16+sqrt(peak*mass*5.8e-8)/(2*sqrt(minimum))
        spread=small*sqrt(maximum)
        bottom=1-defect-spread
        top=sqrt(maximum)+spread
        # Algebraic frame estimates in Classical.md; check their consequences.
        twist=smooth+2.070*z
        omega=1.205*V+2.10*(sqrt(2)+1)*z+1.30*twist
        v0=sqrt(2)*defect+sqrt(7)*spread
        div=v0+.36*V+2.30*sqrt(2)*z+2.10*z+omega
        # Allow both variation of Y and change of K in transferred chart.
        flux=1.12*(.00160+rv+transfer_cost+8*z+smooth+2*B*rv)
        print(("Long" if i==0 else "Both")+" bands: V_K, frame minimum, maximum, connection, divergence, flux")
        print(" ", *(f"{x:.7f}" for x in (V,bottom,top,omega,div,flux)))
        receipts.append((defect+spread,omega,div,flux,top))
        assert V<vk and bottom>lcap and top<1.011
        assert omega<wcap and div<vcap and flux<gcap
    distortion=exp(3.2*B+3*Z)/(1-amplitude)**2/(.987-N-E)-1
    print(f"Wall weight distortion estimate {distortion:.6f} < 0.020.")
    assert distortion<.020
    assert hypot(.00160,.00085)<.0021

    (l,o,v,G,u),(h,w,d,F,t)=receipts
    al,ah=l+sqrt(2)*o,h+sqrt(2)*w
    deriv=al+ah+al*ah+2*v*d
    riem=2*o*(d+t/sqrt(2)+w)+2*w*(v+u/sqrt(2)+o)+4*w*o
    tension=8*.174*1.1*sqrt(.0017*.0239)
    off=deriv+riem+tension+28/11*G*F
    print(f"Extra metric coupling: derivative {deriv:.6f}, curvature {riem:.6f}, "
          f"tension {tension:.6f}, total with flux {off:.6f}.")
    assert off<.14 and sqrt(56/11)*max(G,F)<.055

    # In the homogeneous reference split the flux waves are orthogonal.
    # A variable quadratic weight mixes the bands. Conditional check:
    # its spectrum on the independent flux coordinates lies in [.96,1.12].
    # Subtract the midpoint to bound the flux-flux cross entry.
    gmin, gmax = .96, 1.12
    flux_cross = sqrt(56/11*gmax)*max(G,F)
    coupling = np.linalg.eigvalsh([[.131, .041], [.041, .080]])[-1]
    assert off < .131 and flux_cross < .041 and coupling < .160
    fixed = []
    for (loss, conn, dv, f, _), rho in zip(receipts, [.0017, .0239]):
        metric = ((1-loss-sqrt(2)*conn)**2
                  - 4*conn*(dv + 1.011/sqrt(2) + conn) - 4*conn**2
                  - 2*dv**2 - 8*.174*1.1*rho)
        cross = sqrt(56/11*gmax)*f
        fixed.append(np.linalg.eigvalsh([[metric,-cross],[-cross,gmin]])[0])
    assert fixed[0] > .870 and fixed[1] > .765
    print(f"Given relative flux weights [.96,1.12], reference bulk costs "
          f"{fixed[0]:.6f}, {fixed[1]:.6f} and mixed cap {coupling:.6f}.")

    # Midpoint estimate of the range of the derivative weights, combined
    # with the pressure from differentiating N on w psi^2/2. See §6.
    print("[Model input or derived bound] Test the pressure with the stated tensor bounds.")
    # Enlarge each multiplier to its tabulated all-band cap.
    z=.00044
    tw=smooth+2.070*z
    # All form and scalar factors are estimated in the same gradient norm.
    trans=1.12*(.024+.0137)
    wrapped=1.12*(.024+tw)
    two=1.12*.024
    shape=sqrt(2)*z
    matrix_derivative=2.10*shape
    div=sqrt(5)*matrix_derivative
    wall=sqrt(pi/low[4])*1.15e-5*134
    # Differentiate the static action in xy_fibre/Fields.md, using L=1+p.
    energy=(trans**2+wrapped**2+two**2)/4+8*shape**2+2*wall**2
    gradient=(1+z)*(trans+shape+div)+3*z+1.5*z**2
    # 1.20 covers changes of weights. Use .001 for normalization and
    # allow the same amount again for the negligible 4D curvature term.
    pressure=1.20*(energy+gradient)+.002
    mix=1.2*(3*sqrt(8)*1.15*wall + .002*(1+sqrt(56/11)*.024))
    print("  Pressure majorant and mixed wall half-Hessian:",pressure,mix)
    assert pressure < .09 and mix < .010
    assert 1.5*.978**2-.09>1.31
    assert 1.5*(l+h+l*h)+.09<.18
