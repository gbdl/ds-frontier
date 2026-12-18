"""Uniform Hessian inequalities for the complementary neutral sectors. See notes/Bounds.md.
All assertions are on Arb intervals. Numerical display is illustrative.
Input lengths, localized background bounds etc. are recomputed in check.py.
"""
from profiles_u import (B, X, Y, U, V, Z, F, W, k, Q, u, q, angles, G, delta,
                      low, high, fit, wm, tw, h, P, Dmax, lift, majorant, vals)
from modes import disks

def setup(s,peak):
    # All dimensional derivatives in the inequalities use the *current*
    # k=2 pi/X as unit, even when applied in the frozen center frame.
    assert s < B("2.3e-7")
    eps = B(".00004")
    kmax = k*eps.exp()
    first = next(disks())[1]
    minfib = (B(first.numerator)/first.denominator).sqrt()*2*B.pi()/Y
    M1 = B(".01230")
    assert minfib > M1 and M1/kmax > 3200
    short = sorted([2*B.pi()/length for length in (U,V,Z)])
    assert short[0] > B(".0319") and (short[0]**2+short[1]**2).sqrt() > B(".0465")
    assert 38*2*B.pi()/F > 6*short[0]
    pad2 = 12*2*(4*2*B.pi()*37/(X*Y))
    assert (1+B("34e-6")) < eps.exp() and (1-B("34e-6")) > (-eps).exp()
    # Singular value bounds for center -> current coframe, apart from powers of K.
    # Three mean shear differences, two fitted rows, displacement & strains.
    shear = B("3e-7")*eps.exp() + B(".001")*2*eps.exp()*eps
    drift = 3*shear + fit[0]*P[0]/2 + 20*s
    assert eps+2*drift < B(".00010")
    assert low-2*s > B(".889") and high+2*s < B("1.031")
    assert wm[0] < B(".0018") and tw[0]<B(".1") and lift[0]<B(".000101")
    assert G[0]+2*delta[0]+Dmax[0]*s < B(".033")
    ds = peak*Dmax[0]*s
    assert ds < B(".003")
    # Background four-form: the possibly large Y* plus bounded remainder.
    curl = ds+tw[0]*2*s
    change = (ds+4*tw[0]*s+2*s*wm[0]+s*curl
              +lift[0]*(2*wm[0]*curl+3*curl**2))
    assert B(".001").exp()*(h[0]+change) < B(".12")
    assert B(".001").exp()*(G[0]+2*delta[0]) < B(".033")
    assert B(".001").exp()*(wm[0]+curl) < B(".005")
    K0,K1=B(".889"),B("1.031")
    # Jacobian and inverse frame combined on scalar derivatives.
    e=B(".001").exp()
    assert K0.sqrt()/e > B(".94") and K1.sqrt()*e < B("1.02")
    assert B(2).sqrt()*(1-K0.sqrt())+B(7).sqrt()*B("1.02")*(e-1) < B(".09")
    # Four-form and wall two-form weights.
    assert 1/K1**2/e > B(".92") and e/K0**2 < B("1.30")
    assert B(".98")/e > B(".95") and e/B(".98") < B("1.05")
    assert B(2).sqrt()*(B(5)/9+B(6)/36).sqrt()*B("1.02")*e/K0 < B("1.4")
    # Loose peak cost of coframe derivatives other than grad K.
    assert B("1.5")*B(2).sqrt()*2*(tw[0]+20*ds) < B(".8")
    assert (32*q/(X*Y*U*V*Z*k**2))*(7*eps).exp() < B(".0093")
    assert e/K0 < B("1.14")
    assert (B(30)/11)/8+B(1)/4 < 1  # induced six-volume, allows mixed legs
    Idev=(high+2*s)*(1+2*s)*s.exp()-high
    assert Idev < B(".001")
    assert majorant(s,*vals,peak)[1]*(1+Idev)**2 < B(".00001")
    assert Q*u**2*(-9*eps).exp()/(1+Idev)**2 > B(".99")
    return kmax,pad2

def peaks(cut, kmax, pad2):
    # Sum squared peaks inside each parity sector. Keep fibre labels
    # separate. Use minimum possible vertical mass in that sector.
    from itertools import product
    L2=B(cut)**2+pad2
    assert L2 < (12*B.pi()/Z)**2
    t=B(".4")/L2
    powers,counts={},{}
    for a,b,c in product(range(6),repeat=3):
        key=(a%2,b%2,c%2)
        m2=(2*B.pi())**2*((a/U)**2+(b/V)**2+(c/Z)**2)
        if key[:2]==(0,0): m2+=B(".01230")**2
        if m2>L2: continue
        assert L2>m2
        v=m2*t
        integral=((-v).exp()/m2+(X+Y)/(2*m2.sqrt())*v.sqrt().erfc()
                  +X*Y/(4*B.pi())*(-(-v).ei()))
        d=((L2-m2)/(4*B.pi())).sqrt()
        count=B(1).exp()*(1+X*d)*(1+Y*d)
        signs=2**sum(i!=0 for i in (a,b,c))
        power=min((B(".4").exp()*integral).upper(),(count/m2).upper())
        powers[key]=powers.get(key,0)+signs*kmax**2*power
        if c==0: counts[key]=counts.get(key,0)+signs*count
    return (max(g.upper() for g in powers.values()).sqrt(),
            max(g.upper() for g in counts.values()).sqrt())

def test(cut, inputs):
    M,T=peaks(cut,*inputs)
    r=B(1)/3200
    l,H,v0=B(".94"),B("1.02"),B(".09")
    n=B(11).sqrt()
    omega=B("1.4")*B(".033")*M+B(".8")*r
    v=v0+(n+1)*omega
    # Einstein metric, tension, divisor.
    riem=2*omega*(v0+H+n*omega)+4*omega**2
    assert l>2*omega
    metric=((l-2*omega)**2 - 2*v**2 - 2*riem
            -8*B(".0093")/2*B("1.14")*M**2 - 8*B(".00001")*2*r**2)
    # Fitted external logarithmic warp gradient times test wave <= 2*omega.
    scalarR=4*n*H*omega + (3*n*n+3)*omega**2
    g=B("1.30").sqrt()*(B(".033")*M+B(".12")*r)
    w=B("1.05").sqrt()*B(".005")*3*r
    reverse=B("1.5")*l**2-scalarR-4*omega*H-(g*g+w*w)/2
    # Centre wall coframe d vs coefficient gradient. The commutator
    # of the two horizontal derivatives contributes at most 0.2r.
    a0=(1-B(".2")*r).sqrt()-B(".1")*r
    a1=(1+B(".2")*r).sqrt()+B(".1")*r
    assert a0>B(".999") and a1<B("1.001")
    a0,a1=B(".999"),B("1.001")
    # Linear form lift in center norm, quadratic lift in L1 and L2.
    b=B(".000101")
    j=B("1.001")*B(".005")*(r+6*b*a1)
    ca=lambda x,y: B("1.001")*(x*a1/2+3*b*y*a1*a1)
    cs=2*B("1.30")*(B(".033")*ca(M,T)+B(".12")*ca(r,1))
    # x=||Dh||/sqrt(8), y=||dc||/2, z=||Da||/2.
    # Cross entries are absolute bounds (the quadratic contains twice each).
    xy=B(2).sqrt()*2*g*B("1.30").sqrt()
    xz=xy*j+B(2).sqrt()*2*w*B("1.05").sqrt()*a1
    yz=B("1.30")*j
    flux=B(".92")
    wall=B(".95")*a0**2-cs
    f=B('.18')  # scale of the form slot in the row comparison
    floor=min(metric-f*xy-xz,flux-(xy+yz)/f,wall-xz-f*yz)
    print("Complementary neutral sectors", cut, "peak bounds", float(M), float(T))
    print("  diagonals",*[float(v) for v in (metric,flux,wall)])
    print("  absolute off-diagonals",*[float(v) for v in (xy,xz,yz)])
    print("  row floor, reversed warp",float(floor),float(reverse))
    print("metric positive, divergence loss, curvature loss, other losses",
          *map(float,((l-2*omega)**2,2*v**2,2*riem,(l-2*omega)**2-2*v**2-2*riem-metric)))
    print("wall positive and bulk loss",float(B(".95")*a0**2),float(cs))
    print("flux g, wall w, linear lift j",*map(float,(g,w,j)))
    return metric,flux,wall,xy,xz,yz,floor,reverse
