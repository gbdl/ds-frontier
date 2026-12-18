"""Extend the 12% profile Hessian to the cylinder. Use the current
gradient in the norm, but KEEP the reference wave list and transverse
polarizations. Include the homogeneous exact flux in profile units."""
from geometry import *
from flint import arb_series as Series
ctx.cap=4
t=Series([0,1])

def wave_caps():
    # Upper counts for the entire active family before quotienting.
    # Count by enclosing unit squares about the shifted lattice in a
    # slightly larger disk in physical momentum units.
    kx,ky,ku,kv,kz=[2*pi/ctr[i] for i in base]
    assert min(ku,kv,kz)*4>B('.12')
    full=short=B(0)
    for a,b,c in product((-2,0,2),repeat=3):
        h=B('.12')**2-(a*ku)**2-(b*kv)**2-(c*kz)**2
        if h<0:continue
        assert h>0
        N=pi*(h.sqrt()+norm([kx,ky])/2)**2/(kx*ky)
        full+=N
        if a or b or c:short+=N
    assert full<B(10000)**2 and 159*ky>B('.12')
    # Full derivative peak <= 10000. Full amplitude peak <2.
    dy=B('.0057')
    point=pi**2/3+sum(2*((dy/i)**2+pi*dy/i) for i in range(1,159))
    point+=short*(B('.000132')/2)**2
    assert point<4
    print("Full derivative and squared amplitude caps",float(full.sqrt()),float(point))

def majorant(s, inv, high, pm, h, tw, wm, gs, D, lift, peak, fixed=False):
    """All powers of profiles, with optional mean derivatives in the inputs."""
    L = 1 if fixed else 1 + 2 * s
    inv = inv / (1 - 2 * s * inv)
    e = (B("1.42") * s).exp()
    frame = (3 * s).exp()
    # Tangential wall curl and four-form, normal lift of CS transgression.
    curl = (D + tw) * s
    tang = lift * (2 * wm * curl + 3 * (peak * D + 2 * tw) * s * curl)
    dg = (D + B("1.01") + 2 * tw + wm) * s + s * curl + tang
    rotated = frame * dg
    shape = L * e**3 * D * s
    trace = L * e * B(".71") * D * s
    trans = L * inv * (e * (D * s + h * s + rotated) + 2 * (e - 1) * gs)
    wrapped = L * inv * (pm + (frame - 1) * (tw + h) + frame * (D * s + rotated))
    two = L * (4 * s).exp() * dg
    wall = L * inv * (wm + B("1.42") * ((frame - 1) * wm + frame * (1 + 2 * s) * curl))
    squares = [shape, trace, trans, wrapped, two, wall]
    N = sum(x * x for x in squares) / 4
    # Algebraic unimodular curvature term, and integrated divergence.
    N += B(".75") * L**2 * e**10 * (D * s) ** 2
    if not fixed:
        N += 4 * L * e**2 * (D * s) ** 2
        N += D * s * e * (trans + B(".71") * trace) + B("1.5") * (D * s * e) ** 2
    I = (high + 2 * s) * L * s.exp() - high
    return squares, N / (1 - I) ** 2


def hessian(z,ball,even):
    assert z['short']<B('.000132') and z['yx']<B('.0057')
    assert z['fit']<B('.01') and z['sin']<B('.09')
    assert z['fit']/B(5).sqrt()+z['hb']+z['delta']<B('.005')
    r=B('.51') if even else B('1.001')
    low,high=z['low'],z['high']
    P=z['P']
    pm=(1+z['fit'])*P
    h=z['M']+pm
    tw=z['T']+z['fit']*P
    wm=high*z['W']/(1-z['mean'])
    gs,lift=z['gs'],z['lift']
    vals=[1/low,high,pm,h,tw,wm,gs,B(1),lift]
    strain=norm([r*B('.71')*B('1.10')*(tw+h),2*B('1.42')*gs,
                 3*wm,B('.36')*(tw+h)])
    other=norm([r*h,r*(z['T']+2*z['fit']*P),r*(tw+wm)+2*lift*wm*(1+tw),
                r*(pm+wm)/low,z['fit']])
    base=(1-z['sin']**2).sqrt()
    theta=B('.125') if even else B('.15')
    assert base>other
    x=1-(1/theta-1)*strain**2
    y=(1-theta)*(base-other)**2
    principal=min(x.lower(),y.lower())/(2*high**2)
    ss,_=majorant(t,*vals,10000,fixed=True)
    n0=sum(x[0]**2 for x in ss)/4
    n1=sum(x[0]*x[1] for x in ss)/2
    # For S0*S2 put each of the two variations in rms. The exact
    # homogeneous column costs 1.01 independently of r.
    v=list(vals)
    v[7]=(1+B('1.01')*max(B(0),1-r))/r
    ss2,_=majorant(r*t,*v,1,fixed=True)
    cost=sum(x[0]*x[2] for x in ss2)
    chi=principal-z['sin']**2-cost-4*n1*B('.01')-20*n0
    warp=3-8*n0-16*n0*B('.01')-6*n0*B('.01')**2
    big=B('.015')
    assert 2*big<low and (high+2*big)*(1+2*big)*big.exp()-high<1
    assert ball<big/3
    _,N=majorant(big,*vals,10000)
    drift=6*N*ball/big**3
    return chi-drift,warp-drift
