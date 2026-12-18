"""Norm screen for homogeneous local monomials and the periodic wall gauge loop."""
from gauge_terms import *
def bg(y):
    (X,Y,U,V,F,W,Z),(dx,dy,dw),unit=geom(y)
    a=4*F/(X*Y); l=8*base.Q/(U*V*F*Z)
    # components in ordered x,y,u,v,f,s. z leg suppressed. expand -l(u-dx x)(v-dy y)(f-dw s)
    h=np.zeros((6,6,6),dtype=np.result_type(y,1.))
    def seth(i,j,k,c):
        h[i,j,k]=h[j,k,i]=h[k,i,j]=c
        h[i,k,j]=h[j,i,k]=h[k,j,i]=-c
    seth(2,3,4,-l);seth(0,3,4,l*dx);seth(1,2,4,-l*dy);seth(2,3,5,l*dw)
    seth(0,3,5,base.Q*2/3/(X*V*W*Z)-l*dx*dw)
    seth(1,2,5,base.Q*2/3/(Y*U*W*Z)+l*dy*dw)
    seth(0,1,4,base.Q*79966/(X*Y*F*Z)-l*dx*dy)
    r=a*a/2*np.diag([-1,-1,0,0,1,0])
    b=np.einsum('aij,bij->ab',h,h)/2
    return r,b,a,np.sqrt(np.trace(b)/3),np.sqrt(2/3)*2*pi/(X*U),Z,unit
def monomials(y,wall,d):
    # Normalized tensor products: R in raw Riemann norm, H&G&F in form norm, gradients in Euclidean norm.
    r,b,a,g,f,Z,unit=bg(y)
    blocks=[]
    for lab,k,v,ix in [('R',2,np.sqrt(2.75)*a*a,4),('H' if wall else 'G',1,g,3 if wall else 4),('F',2,f,2)]:
        if not wall and lab=='F':continue
        for j in range(d-k+1):
            blocks.append((lab,j,k+j,v))
            # Each connection is a fixed rotation of rate |a|/2; restricted to a TA of rank r its 3 generators' Casimir <= r(r+1)
            v*=abs(a)*math.sqrt((ix+j)*(ix+j+1))/2
    def walk(start,deg,L,v):
        if deg==0:
            if len(L)<(2 if wall else 4) or sum(x[0]=='F' for x in L)==1:return
            if all(x==('F',0) for x in L) and len(L)==3:return # constant Cartan two-form, E8 has no symmetric cubic
            yield tuple(L),v*unit*(1/Z if wall else .25)
            return
        for i in range(start,len(blocks)):
            l,j,n,b=blocks[i]
            if n<=deg:yield from walk(i,deg-n,L+[(l,j)],v*b)
    return dict(walk(0,d,[],1.))
def wallg(y,cut):
    # Loss bound for a free E8-vector loop, inserting T_ab (1/2 tr F^ac F^b_c).
    # Constant T=Ric or <i_a H,i_b H>. Take absolute value before sum, |tr U|<=248.
    (X,Y,U,V,F,W,Z),(_,_,dw),unit=geom(y)
    r,b,a,g,f,_,_=bg(y)
    tot=np.zeros(2);u,v=np.indices((math.ceil(cut/158)+1,math.ceil(cut/106)+1))
    n=(u*158)**2+(v*106)**2;signs=(1+(u!=0).astype(int))*(1+(v!=0).astype(int))
    for s in range(math.ceil(cut/81)+1):
        for t in range(math.floor(5*s/6-cut/1150),math.ceil(5*s/6+cut/1150)+1):
            d=n+(81*s)**2+(1150*(t-5*s/6))**2;j=(d>0)&(d<=cut**2)
            hu,hv,hw,hf=U*u[j],V*v[j],s*W,F*(t-5*s/6)+dw*s*W
            l=hu**2+hv**2+hw**2+hf**2
            for i,T0 in enumerate((r,b)):
                Tr=T0[2,2]*hu**2+T0[3,3]*hv**2+T0[4,4]*hf**2+T0[5,5]*hw**2+2*T0[4,5]*hf*hw
                tot[i]+=(2 if s else 1)*np.sum(signs[j]*np.abs(8*np.trace(T0)-80*Tr/l)*l**(-5))
    return unit*kap*4/Z*math.gamma(4)/(4*pi**5)*.5*248*8/(2*pi)*tot
if __name__=='__main__':
    for cut in (1450,2200):
        m,s,H,V,B,t,k=ref(cut)
        for y in (m,s):
            r,b,a,g,f,Z,unit=bg(y);print('a |G| |F|',a,g,f)
            assert abs(terms(y)['B G8']/(g**8*unit/4)-1)<1.e-12
            print('direct Ric.FF and H.H.FF',*(f*f*(T0[0,0]+T0[2,2])*unit/Z for T0 in (r,b)))
        for d,w in [(8,False),(4,True),(6,True),(8,True)]:
            mn=monomials(m,w,d);sd=monomials(s,w,d)
            for gauge in (False,True):
                ls=[((mn[p]+sd[p])/B,p) for p in mn if any(x[0]=='F' for x in p)==gauge]
                if ls:print('wall' if w else 'bulk',d,'gauge',gauge,'number',len(ls),'max single',max(ls))
        print('vector translated loop |B fraction| <= (Ric, H.H)',(wallg(m,cut)+wallg(s,cut))/B)
