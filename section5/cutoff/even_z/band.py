"""Add the active pair n_z=+/-2, including all mixed x,y waves."""
from fractions import Fraction as Rat
from math import isqrt
from modes import lattice, modes
from force import *

def disk(pair):
    name,lo,hi=pair
    even,peak=modes(*pair)
    base=lattice(lo)
    threshold=(2*Rat("8276.37389")/Rat("196.491773"))**2
    if lo>=threshold:
        z=lattice(lo-threshold)
        assert z==lattice(hi-threshold)
    else:
        assert hi<threshold
        z=[]
    def size(rows,step):
        return sum((1 if n==0 else 2)*(2*(mx//step)+1)
                   for n,mx in enumerate(rows) if n%step==0)
    def upper(step):
        return 1+isqrt(size(base,step)-1+2*size(z,step))
    point=B.pi()**2/3
    for n in range(1,len(base)):
        d=n*X/Y
        point+=2*(1/d**2+B.pi()/d)
    amp=Z/(2*X)
    point+=2*size(z,1)*amp**2
    assert point<4 and upper(1)<2600 and upper(2)<2070
    assert (1+2*amp**2).sqrt()<B("1.001") and (B(".25")+2*amp**2).sqrt()<B(".51")
    if z:
        print("added z=2 max |nx|, |ny| and xy labels before glides",z[0],len(z)-1,size(z,1))
    return even,upper(1),upper(2),len(z)

def slope(scale,rows):
    """Norm and two Taylor orders in the rescaled means. See Reader.md."""
    assert rate(1,0,0,0,0,0,-1)<B("2.1")
    amp=Z/(2*X)
    az=(1-eps)/amp
    c=32*q/(X*Y*U*V*Z)
    H=(B(2*(2*rows-1)).sqrt()*c/k**2*(2*radius).exp()
       *(1/az**4+B.pi()/(2*az**3)).sqrt()*jet(1,11,180))
    cap=B(".043")
    rr=B(2).sqrt()*S([cap*res[0],2*cap*res[1],2*cap*res[2]+11*res[1]])
    var=rr*Kinv
    R=Kinv*(H+var)
    R2=2*R+rr*Kinv**2
    # Derivative of wrapped mismatch and its algebraic parts.
    linear=2*P*R*(Dmax+(2*tw+4*(tw+h))*amp)
    # Weight, residual warp and Einstein-divisor terms.
    linear+=P**2*amp*(R2+2*(H+var))
    linear+=4*(P**2+Wm**2)*(1+Jerr)*amp*H
    # Nonzero endpoint value of the normal harmonic. Wall contains
    # no independent normal profiles. Bound the entire metric/warp
    # pairing without any subtraction of a constant.
    linear+=12*B(2).sqrt()*amp*wm**2*Kinv**2
    show("z-band force (joint units), Poisson row cap",[scale[0]*linear[0]*u,H[0]])
    return scale*linear

def joint(ball,even,peak,rows):
    scale,err,ln=axial()
    items=[ln,even_force(scale,even)]
    if rows: items.append(slope(scale,rows))
    ln=S([norm([a[i] for a in items]) for i in range(3)])
    big=B(".000001")
    assert ball<big/3
    N=lambda r: majorant(r,*data,peak)[1]
    rem=8*scale*(N(big)-2*N(big/2)+N(B(0)))*(ball/big)**2
    return ln,err+ln*ball+rem,u*(ln[1]+2*rem[1]/ball),err,rem
