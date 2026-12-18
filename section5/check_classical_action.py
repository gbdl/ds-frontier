"""Classical bounds at matching radius 16. See Classical.md for the derivation.
Run by itself or as part of 'python run_checks.py classical'.
"""
import sys
from pathlib import Path
from math import sqrt, pi, hypot, exp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_warp_overlap as g
from check_flux_square import profile_bounds
from check_classical_forces import wall_non_x


def upper(name, actual, used):
    print(f"  {name:<39} {actual:.9g} <= {used:.9g}")
    assert 0 <= actual <= used, name
    return actual


def wall_sums(L, P=.36):
    """Bound the number of wall harmonics and sums of |p|^-2 and |p|^-4.
    The last sum only concerns nontrivial u,v twists (commutators).
    """
    x, y, u, v = 2*pi/np.array(L[:4])
    vals = []
    n = np.arange(-int(P/min(u,v))-2, int(P/min(u,v))+3)
    for a in (0, 1/3):
        for b in (0, 1/3):
            c = np.hypot((n[:,None]+a)*u, (n[None,:]+b)*v)
            c = c[c<=P]
            s = np.sqrt(P**2-c**2)
            count = np.sum(1 + 2*s*(1/x+1/y) + pi*s**2/(x*y))
            c = c[c>0]
            t = np.arccos(c/P)
            inv2 = np.sum(c**-2 + 2*(1/x+1/y)*t/c + 2*pi*np.log(P/c)/(x*y))
            inv4 = np.sum(c**-4 + (1/x+1/y)*(t+np.sin(2*t)/2)/c**3
                          + pi*(c**-2-P**-2)/(x*y))
            if a == b == 0:
                q = y*np.arange(1, int(P/y)+1)
                inv2 += pi**2/(3*x**2) + 2*np.sum(q**-2+pi/(x*q))
                non_x = sqrt(inv4 + 2*1.203/y**4 + pi*1.203/(x*y**3))
                if P == .36:
                    upper("untwisted non-x fourth sum (root)",non_x,9.31e7)
                inv4 = 0  # omit commuting Cartan from the quartic estimate
            vals.append([count,inv2,inv4])
    return np.sqrt(np.max(vals,axis=0))


def run():
    axes=g.neighborhood_axes(g.winding_list())
    L,c,ratio,hx,a,C=g.geometry_bounds(axes)
    X,Y,U,V,F,W,Z=np.eye(10)[:7]
    def maxmono(power):
        return np.prod(g.L0**power[:7])*exp(g.offsets(axes,power)[1])
    zmin=1/maxmono(-Z)
    kmax=2*pi*maxmono(-X)
    pr=profile_bounds(axes)
    short,other,osc=g.warp_range(L,c,hx)
    K=pr.k_min
    tilt=hx*C/2
    nu0=sqrt(4*pi*(maxmono(-Z-2*U)/3+(4*.35)**2*maxmono(-Z-2*Y)))
    nu=nu0*pr.k_max/(1-c*L[4]**2/48)
    print("[Calculated here] Wall wave sums.")
    count,peak,l4=wall_sums(L)
    s0=6.325e-9
    lmin=sqrt(pi/L[4])
    A=peak*s0/lmin
    dA=count*s0/lmin+a*kmax*A
    comm=l4*s0/lmin/sqrt(2)
    R2=sqrt(2)
    print("[Calculated here] Fixed-mean neutral scalar chart, radius 16.")
    upper("background twist and flux / k", a+C+hx*C,.1041)
    bstar=a+R2*hx*C
    upper("Bianchi wedge with twist / k",bstar,.10412)
    upper("variation of the two frames",1.47*(2*a+C+2*hx*C),.3062)
    upper("mean mismatch / k",C,.00255)
    upper("coexact flux coefficient",R2*bstar,.1473)
    upper("transverse source coefficient",hypot(a+hx*C,a+C+hx*C),.1473)
    overlap=osc+sqrt(osc**2+osc*ratio)+hypot(a,a+C)*C*hx
    upper("change of transverse Hodge star",2*overlap,.078)
    from check_stiffness import bianchi_rows
    S,j=np.linalg.norm(bianchi_rows(),axis=1)

    print("[Calculated here] Relative stress variations and wall derivative bounds.")
    # For h_w,x use xi/sinh(xi)<=1, plus the pure-x Bianchi adjustment.
    wallmean=c*L[4]**2/48
    wallerr=wall_non_x(L,zmin,c)
    fit=hx/sqrt(5)
    wrms=(fit+pr.delta_k_rms)/(1-wallmean)
    wpeak=(hx+sqrt(5)*pr.delta_k_rms)/(1-wallmean)
    wf=1+wpeak
    missing=wallerr+wallmean*wf
    upper("rms bulk pressure change",fit+(1+hx)*pr.mismatch/K,.0046)
    upper("rms wall pressure change",wrms+wf*missing/K,.0046)
    upper("rms wall pressure/K change",(1+wf/K)*missing/K,.0046)
    upper("peak magnetic amplitude / k",nu,.000884)
    frame=exp(2*tilt)  # converting up to two fibre legs
    assert frame < 1.001  # used in the single gauge variation in check_short_packets.py
    shear=a+R2*tilt
    upper("wall curl shear",shear,.102)
    upper("self-dual or anti-self-dual curl",hypot(1,shear),1.006)
    upper("full curl",frame*(1+a),1.105)
    upper("connection peak per unit r",frame*A,.04683)
    upper("curl peak per unit r",frame*dA,.00908)
    upper("twisted inverse fourth sum (root)",l4,5.30e6)
    upper("commutator coefficient",frame*comm,.240)
    print("[Calculated here] Lift from the wall to the bulk, linear to cubic.")
    # Interpolate T and minus its translated pullback (Classical, note 3).
    # Isometry bounds the lift by the size of T and its normal derivative
    # by 4/Z times that size. Normal and tangential legs are orthogonal.
    gb=pi/2
    lmax=sqrt(pi/zmin)
    wedge=sqrt(1.5)
    A,dA=frame*A,frame*dA
    F,cc=1.105,.240
    Zk=2*pi*maxmono(Z-X)
    def lift(gap_ratio=1.):
        return frame*hypot(4*nu*gap_ratio, Zk*nu*wedge*F)
    q1=upper("linear lift, rms",lift(),.00354)
    qH=upper("linear lift from short wall wave",lift(kmax/.12),2e-6)
    upper("quadratic lift, k times L1",frame*(2*F+Zk*wedge*F**2/2),2.22)
    upper("quadratic lift, rms",frame*hypot(2*lmax*A*F,gb*wedge*dA*F/lmin),.174)
    upper("cubic lift, rms",frame*hypot(4*lmax*A*cc/3,2*gb*wedge*dA*cc/lmin),.072)
    # The constant tangential test form has a normal leg. Only the
    # normal lift survives. The zero-mean projection picks the fit.
    upper("mean lift / linear cap",(4*nu0*(wpeak+wf*(frame-1)))/.00354,.010)
    print("[Calculated here] Matched classical Hessian in gradient units.")
    trace=sqrt(1+(pi*maxmono(Z-X))**2/3)
    P=C*(1+hx)
    H=pr.k_max
    energy=(P**2/4+nu**2)/K  # upper numerator/k^2
    # I=<K(1+p) exp(tr(d)/2)>. Norms below are for either unit axis.
    # Take both axes simultaneously at their maxima for an overestimate.
    I1=.00376*(R2+1)
    I2=j*(R2+1)+H*(1+R2)
    slope=.20*.001*sqrt(2.39e-6) # slope/k per unit gradient
    # Infer numerator slope from F'=N'-2N I'. The check of F' is independent.
    newton=2*(slope+2*energy*I1)*I1+energy*(2*I2+3*I1**2)
    stress=(P**2/4+(trace*nu)**2)/K
    leading=-8/3+1/6+1
    assert abs(leading+1.5)<1e-14
    upper("warp loss at matched fields",stress+newton,.010)
    metric=2*(nu*trace)**2/K*(2*R2**2+2*R2*j/K+(j/K)**2)
    upper("wall metric + Planck normalization",metric+newton,.004)
    upper("warp loss across displacement",stress+newton+.0041,1.5-1.484)

    # Mixed entries Q_bA and Q_pA. Magnitudes of bilinear terms are 2Q.
    da=1.006
    wa=nu*trace/K*(da*(2*R2+j/K)+R2*S*F)
    wp=nu*trace/K*2*da
    def bulk_lift(q):
        # Polarize the three flux squares. Moving frame against P* included.
        eps=.022*C*j/K
        return ((2+eps)/(4*K**2) + P*(1.47*R2+R2*S)/(4*K))*q
    def warp_lift(q):
        return (1/(2*K)+P/(2*K))*q
    upper("bulk-wall (wall stress)",wa,.0075)
    upper("bulk-wall (induced flux)",bulk_lift(q1)+newton,.0022)
    upper("warp-wall total",wp+warp_lift(q1)+newton,.004)
    # For a high wall momentum, constant tangential pairings vanish.
    # Replace F*/K^n by (F*/K^n - F0), n=1 or 2.
    deviation=max(wf/K**2-1,1-(1-wpeak)/H**2)
    small=deviation+4*tilt
    bh=nu0*trace*small*(da*(2*R2+j)+R2*S*F)+bulk_lift(qH)+newton
    ph=nu0*trace*small*2*da+warp_lift(qH)+newton
    ah=(1/K-1/H)/2*(1+shear)**2 + 6*tilt/K + P*2.22/(2*K)+q1**2/(4*K**2)
    print("[Calculated here] Additional wall modes at the displaced background.")
    nL,pL,_=wall_sums(L,.12)
    dL=frame*s0/lmin*(nL+a*kmax*pL)
    Astep=A*.00245
    Fpeak=nu*kmax/lmin + dL*.00160 + dA*.00085 + Astep**2
    upper("displaced F peak",Fpeak,1.15e-5)
    # Bound change of curvature integrated over the wall, using the
    # *orthogonal* linear gradients of the two bands.
    assert F*hypot(.0016,.00085)+cc*.00245**2<1.15*.0021
    add_gap=.00935
    upper("charged curl spin ratio at high gap",
          2*nu*kmax/(lmin*add_gap**2),.0008)
    high_lift=frame*hypot(4*lmax*Fpeak/add_gap,
                           2*gb*wedge*Fpeak*1.15/lmin)
    upper("added-mode wall lift",high_lift,.002)
    # Five transverse directions, one of them normal to the wall.
    trace_f=sqrt(.011**-2+L[4]/(2*.011))
    upper("wall trace for a fibre harmonic",trace_f,134.)
    import check_wall_pressure as stress_test
    stress_test.run(L,zmin,c,kmax,hx,a,C,upper)
    print("[Calculated here] Band overlaps from the matched fields.")
    import check_band_separation as sep
    LL,HH=sep.run(L,[1/maxmono(-q) for q in (X,Y,U,V,Z)],c,hx,a,C,kmax)
    sep.matrix(K,H,C,hx,tilt,S,j,LL,HH,newton,metric,stress,
               bh,ph,wa+bulk_lift(q1)+newton,wp+warp_lift(q1)+newton,ah)


    # The Hessian-change majorant has nonnegative coefficients and no
    # constant term after subtracting its value at zero.
    upper("average change on long ray / cap",max(.0067/.021,.0016/.00305)/2,.37)
    print("[Calculated here] Transfer and frame contractions. See Classical.md for scope.")
    import check_frame_bounds
    check_frame_bounds.run()
    # Check both the directed soft axis and the ellipsoid in the remaining axes.
    import check_finite_well as well
    basis=well.reference_basis(well.model.images(1900/.998))[1]
    copy=np.loadtxt(Path(__file__).parent/'independent'/'well12'/'axes.txt')
    assert np.max(abs(basis[:,0]-copy[:,0]))<1e-8
    assert np.max(abs(basis[:,1:]@basis[:,1:].T-copy[:,1:]@copy[:,1:].T))<1e-8
    print("The independent calculation uses the same directed interval and transverse ellipsoid.")


if __name__ == '__main__':
    run()
