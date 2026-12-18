"""Neutral fibre and odd-u/v sectors. Same fixed reference waves/gauge
as at the center, norms in the instantaneous unwarped frame."""
from envelopes import B,pi,norm,cap,ctr,product
from curvature import majorant
X,Y,U,V,F,S,Z=ctr
k0=2*pi/X

def peaks():
    # Fixed component Laplacian. 12 ladder spacings for whole tensor
    # groups and a derivative. Verify the minimum vertical gap.
    assert 24*2*pi/F>B('.12')
    assert 3*2*pi/F>B('.01230') and 2*pi/S>B('.01230')
    for i in [1,2]:
        for j in range(-4,5):
            v=(j+B(5)*i/6)/S+B('.000603953')*i/F
            assert 2*pi*norm([i/F,v])>B('.01230')
    L2=B('.12')**2+12*2*4*2*pi*23/(X*Y)
    assert L2<(8*pi/Z)**2 and Z>U>V
    t=B('.4')/L2
    powers,counts={},{}
    for a,b,c in product(range(4),repeat=3):
        key=(a%2,b%2,c%2)
        m2=(2*pi)**2*((a/U)**2+(b/V)**2+(c/Z)**2)
        if key[:2]==(0,0):m2+=B('.01230')**2
        if m2>L2:continue
        assert L2>m2
        v=m2*t
        integral=((-v).exp()/m2+(X+Y)/(2*m2.sqrt())*v.sqrt().erfc()
                  +X*Y/(4*pi)*(-(-v).ei()))
        d=((L2-m2)/(4*pi)).sqrt()
        count=B(1).exp()*(1+X*d)*(1+Y*d)
        mult=2**sum(i!=0 for i in (a,b,c))
        power=min(cap(B('.4').exp()*integral),cap(count/m2))
        powers[key]=powers.get(key,0)+mult*k0**2*power
        if c==0:counts[key]=counts.get(key,0)+mult*count
    M=max(map(cap,powers.values())).sqrt()
    T=max(map(cap,counts.values())).sqrt()
    assert M<B('.65') and T<12600 and k0/B('.01230')<B(1)/3200
    print("Reference peak factors",float(M),float(T))

def check(z,s):
    # Homogeneous change of frame B0 gives physical derivatives from
    # the frozen derivatives, before dividing by k. Bound its inverse.
    L=z['L']
    diag=[ctr[i]/L[i] for i in range(7)]
    dmin=min(x.lower() for x in diag)
    dmax=max(map(cap,diag))
    eps=dmax*z['offset']
    mn,mx=dmin-eps,dmax+eps
    scale=cap(z['k']/k0)
    M=B('.65')*scale/mn
    r=scale/(3200*mn)
    # Frozen divergence-free Cartan potential in reference coframe.
    # Measure it by ||da/k|| in the current coframe, bounding the
    # one-form size using the reference curl inequality.
    a0=B('.999')
    assert (1-B('.21')/3200).sqrt()-B('.105')/3200>a0
    Ra=r*mx/(mn*a0)
    Ma=M*mx/(mn*a0)
    T=B(12600)
    low,high=z['low']-2*s,z['high']+2*s
    wlo,whi=z['wallmin']-2*s,high
    tw=z['T']+z['fit']*z['P']
    pm=(1+z['fit'])*z['P']
    wm=z['high']*z['W']/(1-z['mean'])
    D=5000*s
    e=B('.001').exp()
    assert z['fit']*z['P']/2+20*s<B('.00004')
    l,H=low.sqrt()/e,high.sqrt()*e
    # Subtract a multiple of reference divergence (zero). Compare
    # sqrt(mu)E against lambda B0^{-1} acting on current derivatives.
    lam=(dmin+dmax)/2
    dist=[]
    for i in range(7):
        h=low.sqrt().union(high.sqrt()) if i in (4,5) else B(1)
        dist.append(cap(h-lam*L[i]/ctr[i]))
    v0=norm(dist)+lam*eps/(mn*dmin)+B(7).sqrt()*H*(e-1)
    # Connection separated into exact K-rescaling and smooth remainder.
    gs=z['gs']+D/5000
    rough=(2*(B(5)/9+B(6)/36)).sqrt()*H*e/low
    smooth=3*B(2).sqrt()*(tw+20*D)
    omega=rough*gs*M+smooth*r
    # Nondegeneracy of the frozen projected metric gauge. Normalize
    # the gauge derivative by lambda times the reference gradient.
    assert low>B('.88') and high<B('1.03')
    sym=( (dmax-dmin)/2+eps+B('.06')*mx+omega*mx/B('.95') )/lam
    assert sym<B('.30') and (1-B('.21')/3200)/2>B('.70')**2
    n=B(11).sqrt()
    v=v0+(n+1)*omega
    riem=2*omega*(v0+H+n*omega)+4*omega**2
    assert l>2*omega
    # The density has mean 1, negative tension. Absolute divisor
    # allowance covers both signs even for the pure warp test.
    vals=[1/z['low'],z['high'],pm,z['M']+pm,tw,wm,z['gs'],B(1),z['lift']]
    Idev=(z['high']+2*s)*(1+2*s)*s.exp()-z['high']
    assert Idev<B('.001') and majorant(s,*vals,5000)[1]*(1+Idev)**2<B('.00001')
    div=B('.00001')*2*r**2
    metric=(l-2*omega)**2-2*v**2-2*riem-4*z['ck']*e/low*M**2-8*div
    # Form and wall weights on homogeneous instantaneous forms.
    fmin,fmax=1/high**2/e,e/low**2
    wmin,wmax=min(wlo,1/whi)/e,max(1/wlo,whi)*e
    curl=D+2*tw*s
    lift=z['lift']
    change=D+B('1.01')*s+4*tw*s+2*s*wm+s*curl+lift*(2*wm*curl+3*curl**2)
    bg=e*(z['M']+pm+change)
    roughflux=e*z['gs']
    wallflux=e*(wm+curl)
    g=fmax.sqrt()*(roughflux*M+bg*r)
    w=wmax.sqrt()*wallflux*2*r
    reverse=B('1.5')*l**2-4*n*H*omega-(3*n*n+3)*omega**2-4*omega*H-(g*g+w*w)/2-div
    # Unit wall size is curl/2. Both endpoint transgressions retained.
    j=e*wallflux*(Ra+6*lift)
    cs=2*fmax*e*(roughflux*(Ma/2+3*lift*T)+bg*(Ra/2+3*lift))
    xy=2*B(2).sqrt()*g*fmax.sqrt()
    xz=xy*j+2*B(2).sqrt()*w*wmax.sqrt()
    yz=fmax*j
    wall=wmin-cs
    return metric,fmin,wall,xy,xz,yz,reverse,v0,omega
