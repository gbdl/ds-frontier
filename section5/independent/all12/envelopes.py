"""Only the definition of the cylinder uses the manuscript's coordinate data.
No Appendix C force, response, or energy input. python-flint 0.9.0."""
from flint import arb as B, ctx
from pathlib import Path
from itertools import combinations, product
from math import prod
ctx.prec=110
pi=B.pi()
q=(2*pi)**3
axes=[[B(z) for z in s.split()] for s in (Path(__file__).resolve().parents[1]/'well12'/'axes.txt').read_text().splitlines()]
ref=list(map(B,'1681871 8275.79 185.290139 122.606849 1243.45366 93.222734 196.476972'.split()))
ctr=list(map(B,'1682355.29 8276.37389 185.306608 122.617285 1243.52175 93.2368359 196.491773'.split()))
base=[0,1,2,3,6]
def norm(xs):return sum(x**2 for x in xs).sqrt()
def cap(x):return x.abs_upper()
def geometry(left,right):
    def logs(p):
        v=[sum(a*b for a,b in zip(p,col)) for col in zip(*axes)]
        t=B('.050')*norm(v[1:])+B('1e-8')*sum(map(abs,p))
        return (B(left)*v[0]).union(B(right)*v[0])+B(0,t.upper())
    def length(*p):
        return prod(x**a for x,a in zip(ref,p))*logs(p).exp()
    eye=[[int(i==j) for i in range(10)] for j in range(10)]
    L=[length(*v) for v in eye[:7]]
    X,Y,U,V,F,W,Z=L
    dx,dy,dw=[cap(B(s)+logs(v)) for s,v in zip(['1.6234e-7','9.95035e-6','-.000604075'],eye[7:])]
    k=2*pi/X
    vol=length(1,1,1,1,0,0,1)
    c=32*q/vol
    ck=cap(32*q/(2*pi)**2*length(1,-1,-1,-1,0,0,-1))
    # Twist and one-leg flux in instantaneous derivative units.
    a=cap(4/(2*pi)*length(0,-1,0,0,1))
    ell=cap(8*q/(2*pi)*length(1,0,-1,-1,-1,0,-1))
    detune=a*cap(1-2*q*length(1,1,-1,-1,-2,0,-1))
    r1=cap(2*q/(3*2*pi)*length(0,0,0,-1,0,-1,-1))
    r2=cap(2*q/(3*2*pi)*length(1,-1,-1,0,0,-1,-1))
    r3=cap(q*(79966+16*B('.35')**2)/(2*pi)*length(0,-1,0,0,-1,0,-1))
    P=norm([detune,ell*dx,ell*dy,ell*dw,r1+ell*dw*dx,r2+ell*dw*dy,r3+ell*dx*dy])
    M=norm([ell,ell*dy,ell*dw,r2+ell*dw*dy])
    wall=cap((2*q/Z).sqrt())/(2*pi)*norm([cap(2/(B(3).sqrt()*U)),8*B('.35')*cap(1/Y)])
    # One positive winding orbit suffices to lower bound the Casimir.
    dist=norm([cap(U)/2,cap(V)/2,cap(Z)/2,cap(W)/2,cap(F)/12+dw*cap(W)/2])
    cas=16*64*(2*pi)**8*B(945)/(32*pi**5)*dist**(-11)
    unit=cap(k)**2/cas
    # Heat kernel with all-even source density. Upper/lower asymmetric.
    top=B(135000)
    def heat(root):
        h=[cap(L[i])/(4*pi.sqrt()) for i in base]
        val=B(0)
        for n in range(1,6):
            it=2*(top/root).log() if n==2 else 2*(top**(2-n)-root**(2-n))/(2-n)
            val+=sum(prod(g) for g in combinations(h,n))*it
        return cap(c)*(val+(prod(1+a/top for a in h)-1)/(2*k.lower())**2)
    density=q*15/(8*pi**2*7**5)*B(63)/8 * max(B(1),cap(prod(ctr[i] for i in base)/vol))
    # The short-time Newton kernel: at most one charge inside
    # radius 27. Outside, use a Gaussian image sum (see notes).
    assert min(L[i].lower() for i in base)>108
    assert Z.lower()*(B('.25')-16/ctr[6])>27 and Z.lower()/4-16>27
    R=(q/(density*8*pi**2/15))**(B(1)/5)
    far=heat(B(6))+image_tail()
    minus=5*pi/(2*R**3)+far
    grad=(4*(B(5)/2).sqrt()*density+heat(B(2).sqrt()))/k.lower()
    plus=64*cap(c)+heat(B(8))
    G=(ck*minus).sqrt()
    fit=ck*pi**2/12
    delta=fit*P*M/4
    low=1-minus-delta
    high=1+plus+delta
    # Off-axis Poisson rms. Sum nonzero even y rows; all other short
    # indices use the gradient energy identity and their minimum gap.
    A=2*(X/Y).lower()
    hy=ck*(2*(B(4)/3/A**4+3*pi/(4*A**3))).sqrt()
    short=max(cap(l) for l in [U,V,Z])
    hb=norm([hy,G*short/(2*X.lower())])
    hw=hb+G*cap(k*Z)/B(48).sqrt()
    mean=cap(c*Z**2)/48
    tail=ck/20000
    # Angle between frozen and current derivative covectors.
    ratios=[ctr[i]/L[i] for i in base]
    hi=max(cap(x) for x in ratios)
    lo=min(x.lower() for x in ratios)
    shear=hi*(dx+dy+B('.000011'))
    sin=((hi-lo)/2+shear)/(lo-shear)
    return dict(L=L,offset=dx+dy+dw+B('.000615'), k=k,ck=ck,
                wallmin=1-far-delta, grad=grad+2*delta, P=P,M=M,T=a,W=wall,unit=unit,low=low,high=high,gs=G+2*delta,
                fit=fit,delta=delta,hb=hb,hw=hw,mean=mean,tail=tail,
                short=short/X.lower(),yx=cap(Y/X),lift=cap(k*Z)/8,sin=sin)
def slabs(n=64):
    v=[-B('.13')+B('.31')*i/n for i in range(n+1)]
    for i in range(n):yield geometry(v[i],v[i+1])

def image_tail():
    # Shell number j >= 1. At most (j+2)^5 images per density
    # element in the shell [27j,27(j+1)). Integrate time 0..36.
    # erfc(x)+2x exp(-x^2)/sqrt(pi) <= (1+2x) exp(-x^2).
    def term(j):
        x=B(27*j)/12
        return (j+2)**5*pi/(27*j)**3*(1+2*x)*(-x*x).exp()
    assert 2*(B(4)/3)**5*(-3*(B(27)/12)**2).exp()<B('.01')
    return term(1)/B('.99')
