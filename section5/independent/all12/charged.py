"""Positive quadratic coefficient in units Q ||Da||^2/(4 I^2).
No charged cutoff is needed. Each inequality holds on the fitted gauge slice.
"""
from envelopes import B,pi,q,norm,cap
from curvature import majorant

def charges():
    # Twice the t shift is 0 or 1. Use integer triples (3qV,qH,2t).
    rows=[(1,1,1),(1,-1,1),(-2,0,0)]
    adj=[(a-d,b-e,(c-f)%2) for a,b,c in rows for d,e,f in rows
         if (a,b)!=(d,e)]
    mixed=[(sign*a,sign*b,c) for sign in (-1,1) for a,b,c in rows]
    types={(abs(a),abs(b),c) for a,b,c in adj+mixed}
    assert types=={(2,0,0),(0,2,0),(3,1,1),(1,1,1)}
    assert 2+len(adj)+78+27*len(mixed)==248
    # Root 12 under the u transition D_m = exp(i pi H/2).
    assert (rows[0][1]-rows[1][1])%4==2
    assert (1+B(4)/3).sqrt()<B('1.53')
    print("Absolute (3 qV, qH, twice t shift)",sorted(types))

def check(z,s):
    X,Y,U,V,F,S,Z=z['L']
    tw=z['T']+z['fit']*z['P']
    low=z['low']-2*s
    wlo=z['wallmin']-2*s
    whi=z['high']+2*s
    blo=z['wallmin']/(1+z['mean'])
    bhi=z['high']/(1-z['mean'])
    # Orbital frequency of every colour except the magnetic row 3
    # and its conjugate. Root 12 uses the u gap even if t cancels.
    assert min(v.lower() for v in
               [B('.15')*X/F,X/(3*S),X/(3*U),X/(6*V)])>160
    mag=X/(2*pi*U)
    light=B(2)/3*mag
    assert min(v.lower() for v in [X/Y, X/F,X/(3*S),X/(6*V)])**2>3*bhi*cap(light)
    # Rotation per unit normalized Cartan potential. H has sqrt(3)
    # times the norm of V. Universal scale mag/w0 simplifies exactly.
    C=cap(X*(3*Z/(2*q)).sqrt()/2)
    # Peak residual in the *completed* bulk squares. The actual even
    # displacement has peak <= 1.1s and derivative peak <= 5000s.
    D=B(5000)
    pm=(1+z['fit'])*z['P']
    wm=bhi*z['W']
    ss,_=majorant(2*s,1/z['low'],z['high'],pm,z['M']+pm,
                  tw,wm,z['grad'],D,z['lift'],1)
    pressure=norm(ss[2:5])
    transform=(20*s).exp()/low
    diff=2*max(1/wlo-1,whi-1)+2/wlo*((40*s).exp()-1)
    def test(J,r,spin,good):
        # Bounds relative to ||Da|| = 1. The field drift in the
        # unweighted spin term is integrated by parts.
        amp=B('1.1')*s
        dc=(tw+amp*J)*r
        comm=2*tw*r
        l=(1-spin-comm).sqrt()-dc
        h=(1+good+comm).sqrt()+dc
        drift=amp*J*(2*r+tw*r**2)
        bracket=good+J*(D*s+tw*amp)*r**2
        energy=l*l-spin-drift-diff*(h*h+bracket)-2*tw*h*r
        # Normal and tangential quadratic Chern-Simons lift.
        dg=r*h/2+3*z['lift']*(h*h+bracket)
        cost=transform*(2*pressure+4*(2*s).exp()*D*s)*dg
        assert l>0 and amp*J*r<B(".05")
        return energy-cost
    # |qV|=2/3, qH=0. The lowering kernel has no invariant
    # spin-lowering polarization. All spectator waves obey the same bound.
    a=test(B(2)/3*C,1/(blo*light.lower()).sqrt(),bhi/(3*blo),bhi/blo)
    # Other roots: |qV|<=1, |qH|<=2. Bound the combined spin
    # from F_xu and F_xy. The root charge vector has length <1.53.
    bad=bhi*(cap(mag)+8*B('.35')*cap(X/(2*pi*Y)))/160**2
    b=test(B('1.53')*C,B(1)/160,bad,bad)
    return a,b
