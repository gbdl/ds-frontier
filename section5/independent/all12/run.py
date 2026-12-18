from pathlib import Path
import sys
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base/'well12'),str(base/'xy_fibre')]
from envelopes import B,pi,ctr,product,norm,slabs
from curvature import hessian,wave_caps
from forces import force
from projection import test_projection
import charged,neutral
if not __debug__: raise SystemExit("Enable assertions")
print("Four times the lowest spin-lowering projector",test_projection()[1])
wave_caps()
neutral.peaks()
charged.charges()
# Even count via the same disk method with a doubled horizontal mesh.
kx,ky,ku,kv,kz=[2*pi/ctr[i] for i in (0,1,2,3,6)]
cnt=B(0)
for a,b,c in product((-2,0,2),repeat=3):
    r2=B('.12')**2-(ku*a)**2-(kv*b)**2-(kz*c)**2
    if r2>0: cnt+=pi*(r2.sqrt()+norm([kx,ky]))**2/(4*kx*ky)
    else: assert r2<0
assert cnt<5000**2
# Sum inverse frequencies for rms -> peak in the even family.
point=pi**2/12+sum(((B('.0057')/i)**2+pi*B('.0057')/i)/2 for i in range(1,80))
assert point+cnt*(B('.000132')/2)**2<B('1.1')**2
ball=B('6e-7')
for n in [64,128]:
    out=[]
    for z in slabs(n):
        j,jp,_=force(z)
        C,W=hessian(z,ball,True)
        c,w=hessian(z,ball,False)
        assert C>B('.25') and W>B('2.99') and c>B('.117') and w>B('2.99')
        s=norm([j,jp])/min(C.lower(),W.lower())
        assert s<ball
        a,b=charged.check(z,s)
        x,y,v,xy,xv,yv,rev,v0,omega=neutral.check(z,s)
        # Assert each outward-rounded entry in the printed comparison.
        assert x>B('.269') and y>B('.964') and v>B('.598')
        assert xy<B('.093') and xv<B('.000008') and yv<B('.000005')
        assert rev>B('.66') and a>B('.056') and b>B('.79')
        assert s<B('3.49e-7')
        scale=1000*z['unit'].sqrt()
        fall=(j*scale)**2/(2*C)
        rise=(jp*scale)**2/(2*W)
        assert fall<B('.0105') and rise<B('.000037')
        out.append([s,a,b,x,y,v,xy,xv,yv,rev,fall,rise])
    print(n,"closed intervals, full transverse ball and Wilson range")
    labels=['shift','magnetic wall','other wall','metric','flux','Cartan wall',
            'metric-flux','metric-wall','flux-wall','minus warp','fall ppm','rise ppm']
    for i,col in enumerate(zip(*out)):
        lower=i in (1,2,3,4,5,9)
        print(labels[i], 'lower' if lower else 'upper',
              float(min(col) if lower else max(col)))
# Convert quadratic coefficients to Hessians. Common normalization I<1.001.
m=B('.175')
assert B('.269')-B('.093')-B('.000008')>m
assert B('.964')-B('.093')-B('.000005')>m
assert B('.598')-B('.000008')-B('.000005')>m
assert 2*m/(8*B('1.001')**2)>B('.043')
assert 2*B('.056')/(4*B('1.001')**2)>B('.027')
assert 2*B('.79')/(4*B('1.001')**2)>B('.39')
print('PASS fixed-mean profile Hessian at the displaced branch over the well.')
