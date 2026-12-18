"""Integrate the power estimates. No fitted normalizations or stored integrals."""
from two_loop import *
from check_off_shell import comparison
from check_extra_modes import joint_floor, JOINT
import sys
from check_finite_well import WELL_PPM

def show(title,x):
    print(title," ".join(f"{a:.6g}" for a in x))

def domains(n,e,verbose):
    YY,BW,BB=0,0,0
    yt=0
    for f in [False,True]:
        raw,a,b=wall(n,e,f,False)
        m=wall(n,e,f,True)
        c=bb(n,e,f)
        if verbose:
            print("quartic" if f else "cubic pair")
            for k,h in zip(["YY periodic","YY rotations","BW even","BW half",
                            "BW rotations","BB"],[a,b,*m,c]): show(k,h)
        if not f and e==1.11:
            assert 4300<raw<4500
        yt=yt+a
        YY=YY+a+b
        BW=BW+sum(m)
        BB=BB+c
    return yt,YY+BW,BB

def test():
    print("[Calculated here] Two-loop power integrals, with the sizes and choices in Higher.md")
    print("Probe order: B/A long bulk/wall, H/R short bulk/wall.")
    print(" ".join(names))
    ex=marks(1.,[200.,500.,1100.])
    show("One periodic integrand before the measure and ppm conversions",
         ex[:8]/[1e6,1e3,1e3,1e3,1e3,1,1,1])
    for e in [1.11,1.15]:
        print(f"Gaussian width {e:.2f}")
        # With discontinuous late-time stress weights allow 2% quadrature
        # differences. The agreement of the power estimates is a separate test.
        a=domains(32,e,False)
        t,w,b=domains(48,e,'--details' in sys.argv)
        np.testing.assert_allclose([t,w,b],a,rtol=.02,atol=1e-7)
        show("YY periodic",t)
        show("YY+BW",w)
        show("BB",b)
        if e==1.11:
            np.testing.assert_allclose(w[:8],[15,.23,.23,.062,.027,.006,.010,.006],rtol=.1)
            np.testing.assert_allclose(b[[0,1,5]],[14.4,.19,.0013],rtol=.04)
    print("Coincidences at Gaussian width 1.15")
    h=collapse(48)
    show("YY soft before cancellation, then ppm, jB, BB",h[:4])
    show("BW soft: ppm, jB, BB for each of two bubbles",h[4:10])
    np.testing.assert_allclose(h[[0,1,4,7]],[16,.002,.4,2.6],rtol=.07)
    for K in [.12,.36]:
        h=collapse(48,K=K)
        np.testing.assert_allclose(h,collapse(32,K=K),rtol=.001,atol=1e-9)
        print(f"K={K:.2f} hard tangent: jU jA UU AA UA one-hard+long")
        show("YY",h[10:16]);show("BW",h[16:22])
        show("BW normal, coefficient 1.6 then 5.35",h[22:24])
        show("BB reflected then identity: jU, UL",btransfer(48,K))

    show("BW tangent, width 1.11", collapse(48,1.11)[16:18])
    bs=bshort(48)
    show("BW shortest: j translation, j rotation, UL translation, UL rotation",bs)
    assert sum(bs[:2])<.02 and sum(bs[2:])<.002
    # Distinguish the aggregate K^9 transfer estimate and an explicit
    # soft-B projection on the calculated TT vertex with its own coefficient.
    tt=kap*248/(2*(4*pi)**5*840)
    tt_all=h[24:]*(256/2480)*tt*abs(np.log(.36**2))/15
    show("TT projected at unit subtraction scale: jU jA UU AA UA one-hard+long",tt_all)
    show("Projected example divided by aggregate BW power estimate",tt_all/h[16:22])
    assert np.all(tt_all/h[16:22]<.13)
    U,A,M=tt_all[2:5]
    proj=tt_all[:2]+2*np.array([[U,M],[M,A]])@np.array([7.,.85])
    show("Normal large-coefficient test, one long insertion", [h[23]*.023*(202+9*.12*sqrt(600))/1000])
    show("Double counting (excluded): extra K sqrt(t) on the WHOLE coefficient 15", h[24:26])
    UU,AA,UA=h[12:15]+h[18:21]
    motion=2*np.array([[UU,UA],[UA,AA]])@np.array([7.,.85])
    partial=h[10:12]+h[16:18]+motion+[h[22]+.02,0]
    show("Two-hard response through the short box: bulk and wall force",motion)
    show("Illustrative subtotal of hard forces (normal 1.6, shortest .02)",partial)
    show("Same subtotal plus TT illustration",partial+proj)
    assert np.all(partial+proj < [.40,.074])
    x,weights=rule(128)
    z=np.log(2.35e6/30)
    t=30*np.exp(x*z)
    third=1e6*np.sum(weights*z*kap*4/Z/D*2480/(4*pi*t)**5 *
                      counts(t*1.15)[0]*720/(.25*t)**6)
    show("Example next wall order before cancellation, ppm",[third])
    assert 2.6<third<2.8
    r=reflected(96,4)
    np.testing.assert_allclose(r,reflected(48,4),rtol=.003,atol=1e-8)
    show("Reflected shifted-log tangent per pair, seagull, two vertical masters",r[6:])
    np.testing.assert_allclose(r[6:],[.74,.09,.01074,.01876],rtol=.004)
    bits=np.array([6*r[6],2*9*r[7],6*.35*(16*r[8]+40*r[9])])
    show("Leading tangent, figure, vertical and length-stressed sum",[*bits,sum(bits)*.98**-19])
    impulse=3*((180+12*.12*sqrt(900))*.022+(260*sqrt(900)+8*.12*900)*g[0])
    show("Bulk soft returns: three-leg mark, force and cost at 13 ppm",
         [impulse,13*impulse/1000,13e-6*impulse**2/2])
    print("[Estimated by EFT] Remaining insertions and collective allowances are explained in Higher.md")
    # Preserve remaining allowances while raising separated estimates.
    # Compare wall long force to .35 in the allocation, not .38 in the
    # separate sensitivity calculation. Round each excess UP.
    excess=np.maximum(0,w[:8]-[21,.38,.35,.13,.06,.008,.019,.009])
    excess+=np.maximum(0,b[:8]-[20.5,.27,0,.00053,0,.0013,0,0])
    excess=np.r_[excess,np.maximum(0,[w[8]+b[8]-.011,w[9]-.011,max(w[10:12])-.011])]
    factors=np.array([1,100,100,100,100,1000,1000,1000,1000,1000,1000])
    extra=np.ceil(factors*excess)/factors
    show("Additional separated allowances in table order",extra)
    floor,original,warp,x,total=comparison(extra=extra)
    show("Sensitivity: long, original, joint, largest box fraction, ppm",
         [floor,original,joint_floor(original),max(x),total])
    assert floor>.47 and joint_floor(original)>JOINT and warp>0 and max(x)<1 and total<WELL_PPM

if __name__=="__main__":
    test()

