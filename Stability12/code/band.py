"""Neutral family with even u,v,z and arbitrary x,y. Cover before glides."""
from fractions import Fraction as Rat
from math import isqrt, ceil, floor
from itertools import product
from force import *

xf,yf,uf,vf,zf,dx,dy=map(Rat,
    "1682355.29 8276.37389 185.306608 122.617285 196.491773 .0000000883047 .00000994631".split())
def arb(q): return B(q.numerator)/q.denominator
for actual,exact in zip([X,Y,U,V,Z,*angles[:2]],[xf,yf,uf,vf,zf,dx,dy]):
    assert (actual-arb(exact)).contains(0)
# Change of the gradient in units of the current k, including both shears.
for i in (1,2,3,6):
    r=[1]+[0]*6
    r[i]=-1
    assert rate(*r)<B("2.01")
assert all(abs(d)+B(".021")*radius<B(".001") for d in angles[:2])
assert 2*(B(".021")+2*B(".001")*B("2.01"))<B(".09")

def centers(a,b):
    return a*(Rat(1,2)+dx*xf/uf), b*(-Rat(1,2)+dy*yf/vf)

def threshold(m):
    return (2*yf/uf)**2+((m-centers(2,0)[0])*yf/xf)**2

def span(center,r2):
    """Integer coordinates within a squared distance r2, without rounding."""
    p,d=center.numerator,center.denominator
    h=isqrt(floor(r2*d*d))
    return ceil(Rat(p-h,d)),floor(Rat(p+h,d))

def inventory(h2):
    assert h2 < (6*yf/zf)**2 and zf>uf>vf
    out={}
    for a,b,c in product((0,2,4),repeat=3):
        left=h2-(a*yf/uf)**2-(b*yf/vf)**2-(c*yf/zf)**2
        if left<0: continue
        x,y=centers(a,b)
        lo,hi=span(y,left)
        rows=[]
        for n in range(lo,hi+1):
            l,r=span(x,(left-(n-y)**2)*(xf/yf)**2)
            if r>=l: rows.append((n,l,r))
        if rows: out[a,b,c]=rows
    return out

def disk(pair,diagnostic=False):
    name,lo,hi=pair
    waves=inventory(lo)
    assert waves==inventory(hi)
    base=waves[0,0,0]
    point=B.pi()**2/3
    for n in range(1,base[-1][0]+1):
        d=n*X/Y
        mx=base[base[-1][0]+n][2]
        point+=2*(1/d**2+2*(B(2*mx+1)/(2*d)).atan()/d)
    total=[-1,-1] # remove the homogeneous coefficient
    bands=[]
    for (a,b,c),rr in waves.items():
        signs=2**sum(j!=0 for j in (a,b,c))
        size=lambda step: signs*sum(r//step-(l-1)//step
                     for n,l,r in rr if n%step==0)
        count,even=size(1),size(2)
        total[0]+=count
        total[1]+=even
        if a or b or c:
            amp=1/((a*X/U)**2+(b*X/V)**2+(c*X/Z)**2).sqrt()
            for n,l,r in rr:
                gap=(amp**(-2)+((n-arb(centers(a,b)[1]))*X/Y)**2).sqrt()
                # One peak plus the centered integral over a row of this length.
                point+=signs*(1/gap**2+2*((r-l+1)/(2*gap)).atan()/gap)
            # The stationary force is zero for odd m or n. Use all m,
            # but only the y rows that actually have an even m.
            rows=sum(n%2==0 and r//2>(l-1)//2 for n,l,r in rr)
            if even: bands.append((signs,rows,amp,c==0))
            print("  |u,v,z labels|",a,b,c,"cover / all-even",count,even)
    amp=Z/(2*X)
    print("squared amplitude cap",float(point))
    if diagnostic: return point
    assert point<4
    assert (1+3*amp**2).sqrt()<B("1.001") and (B(".25")+3*amp**2).sqrt()<B(".51")
    peak,evenpeak=[1+isqrt(n) for n in total]
    print("cutoff",name,"cover and stationary derivative caps",peak,evenpeak)
    return base[-1][0]//2,peak,evenpeak,bands

def slope(scale,signs,rows,amp,wall):
    """Taylor bounds on localized bulk and independent wall forces."""
    row=lambda a: (1/a**4+B.pi()/(2*a**3)).sqrt()
    pref=B(signs*rows).sqrt()*cc/k**2*(2*radius).exp()*jet(1,11,180)
    H=pref*row((1-eps)/amp)
    cap=B(".043")
    rr=B(signs).sqrt()*S([cap*res[0],2*cap*res[1],2*cap*res[2]+11*res[1]])
    var=rr*Kinv
    R=Kinv*(H+var)
    R2=2*R+rr*Kinv**2
    # Normal lift of the wall potential is included in wm*amp.
    linear=2*P*R*(Dmax+(2*tw+wm+4*(tw+h))*amp)
    linear+=P**2*amp*(R2+2*(H+var))
    linear+=4*(P**2+Wm**2)*(1+Jerr)*amp*H
    linear+=12*B(2).sqrt()*amp*wm**2*Kinv**2
    if wall:
        # At the wall all even normal Fourier coefficients of K* add.
        # Independent V,H gauge potentials occur once, with no z index.
        Hw=H+pref*6*row(2*(1-eps)*X/Z)
        Rw=mi*Kinv*(Hw+var)
        linear+=2*Wm*B("1.42")*Rw*(Dmax+tw*amp)
    return scale*linear
def joint(ball,even,peak,rows):
    scale,err,ln=axial()
    items=[ln,even_force(scale,even)]
    for band in rows: items.append(slope(scale,*band))
    ln=S([norm([a[i] for a in items]) for i in range(3)])
    big=B(".000001")
    assert ball<big/3
    N=lambda r: majorant(r,*data,peak)[1]
    rem=8*scale*(N(big)-2*N(big/2)+N(B(0)))*(ball/big)**2
    return ln,err+ln*ball+rem,u*(ln[1]+2*rem[1]/ball),err,rem
