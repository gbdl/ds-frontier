"""Isolated insertions in the leading mean potential. ell_11=1.
Cross-products are specified here to avoid treating classes of tensors as one number.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from response import *
import itertools,math
# t8t8 R^4 in the three-dimensional curved block, using rank-one skew pairs
# Rij,kl = sum_s k_s J^s_ij J^s_kl.  The other factors here are flat.
def t8t8():
    jj=[];kk=[-.75,.25,.25]
    for i,j in [(0,1),(0,2),(1,2)]:
        t=np.zeros((3,3));t[i,j]=1;t[j,i]=-1;jj.append(t)
    def t8(a,b,c,d):
        tr=np.trace
        return 8*tr(a@b@c@d+a@c@b@d+a@c@d@b)-2*(tr(a@b)*tr(c@d)+tr(a@c)*tr(b@d)+tr(a@d)*tr(b@c))
    return sum(np.prod([kk[i] for i in I])*t8(*[jj[i] for i in I])**2 for I in itertools.product(range(3),repeat=4))
T8=t8t8()
# Integral <|partial_tangent^r K|^2> at the HW wall, flat linear monopole.
# Use a discrete y sum at small q if r=1 (not used here).
def profile(y,r,n=7):
    (X,Y,U,V,F,W,Z),_,unit=geom(y)
    u,v,w,h,t=quad(n)
    p=4*pi*np.sqrt((u/U)**2+(v/V)**2)+h/2
    C=32*base.Q/(X*Y*U*V*Z)
    return np.sum(w*t/2*p**(2*r-3)*(p*Z/4/np.sinh(p*Z/4))**2)*X*Y*C*C/(8*pi)
def terms(y,only=None,b2=0):
    (X,Y,U,V,F,W,Z),(dx,dy,dw),unit=geom(y)
    q=base.Q;a=4*F/(X*Y);B0=8*q/(U*V*F*Z)
    g=(B0*B0*(1+dx*dx+dy*dy+dw*dw)+(q*(2/3)/(X*V*W*Z)-B0*dw*dx)**2+(q*(2/3)/(Y*U*W*Z)+B0*dw*dy)**2+(q*(79966+16*b2)/(X*Y*F*Z)-B0*dx*dy)**2)
    top=(q*(79966+16*b2)/(X*Y*F*Z)-B0*dx*dy)**2  # xy f z, three nil legs
    singlet=(B0*dw)**2          # uv s z, zero nil legs
    dg=a*a/2*(g-top-singlet)   # one or two nil legs
    r=-a*a/2;rr=11*a**4/4
    dr=4*a**6 # |nabla R|^2, traceless norm 8a^4/3 times 3a^2/2
    f=2*pi/(X*U); ff=2*f*f/3+2*(8*pi/(X*Y))**2*b2 # tr F^2 as a form with half the manuscript trace = Tr_3
    df=a*a/2*ff
    # a power of R means scalar curvature, rr means full Riemann contraction.
    bulk={'(Riem2)^2':rr*rr,'t8t8 reference':-2*pi*pi/(3*256*24)*T8*a**8,
          'R Riem2 G2':r*rr*g,'Riem2 G4':rr*g**2,'R G6':r*g**3,'G8':g**4,
          'Riem2 dG2':rr*dg,'R G2 dG2':r*g*dg,'G4 dG2':g*g*dg,'(dG2)^2':dg*dg,'dR2 G2':dr*g}
    # H=i_n G; smooth internal background G is entirely normal-legged.
    wall={'Riem2':rr,'dH2':dg,'R H2':r*g,'H4':g*g,'R F2':r*ff,'dF2':df,'H2 F2':g*ff,
          'F2 squared':ff**2,'Riem2 F2':rr*ff,'dH2 F2':dg*ff,'R^3':r**3,'dR2':dr,
          'Riem box^2 Riem':6*a**8}
    out={'B '+k:unit*v/4 for k,v in bulk.items()}
    out.update({'W '+k:unit*v/Z for k,v in wall.items()})
    out['W matched gauge']=unit/Z*ff # coefficient is 2 pi at leading order
    Tplane=16/(X*Y*U*V*Z) # area/volume * 1/4 = (32*2)/4 in common normalization
    out.update({'P incident G2':unit*Tplane*g,'P pullback Ric':unit*Tplane*(-r),
                'P mismatch':unit*Tplane})
    if only in (None,"P tide2"):out["P tide2"]=unit*Tplane*tide2(U,V,Z,18)
    for j in (2,3,4):
        if only not in (None,"L metric "+str(2*j)):continue
        # intrinsic Riem(-Delta)^(j-2)Riem for linear metric of an OM5; six-form partner excluded
        out['L metric '+str(2*j)]=2*unit/Z*profile(y,j)
    return out
def valgrad(y):
    e=terms(y)
    d=np.array([list(terms(y+1.e-20j*v).values()) for v in np.eye(10)]).imag.T*1.e20
    return {n:(E,g) for (n,E),g in zip(e.items(),d)}
if __name__=='__main__':
    m,s,H,E,B,t,k=ref(2200);print('T8',T8,'V,B',E,B)
    b=terms(s)
    for n,v in terms(m).items(): print(n,v,(b[n]-v)/B)
