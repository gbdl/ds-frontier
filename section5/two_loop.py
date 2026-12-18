"""Positive power-counting integrals for the 69 ppm row. See Higher.md."""
import numpy as np
from math import pi, sqrt, gamma
from scipy.special import digamma

kap=(2*pi)**8/2                  # kappa_11 squared
lb2=2*(2*pi)**7
D=1.479e-17
s0=6.325e-9                     # maximum sqrt(D), independently of D minimum
G=s0/sqrt(pi/209)
gc=sqrt(30/248)
U,V,Z=175.,115.,187.
lo=[1492000,7648,U,V]
hi=[1972000,9069,199,132]
B=np.array([.12,.36])
g=8*s0*np.sqrt([7,23])
positions=[(0,0),(1,1),(0,1),(0,2),(1,3),(0,3),(1,2),(2,2),(3,3),(2,3)]
names="ppm jB jA jH jR BB AA BA BH AR BR AH HH RR HR".split()

def theta(t,a,b=0):
    """Sum exp[-a^2(n+b)^2/(4t)], Poisson transformed at large t."""
    c=a*a/(4*t)
    b=b-round(b)
    direct=np.zeros_like(c)
    dual=np.ones_like(c)
    for n in range(-4,5):
        direct+=np.exp(-c*(n+b)**2)
        if n>0:
            dual+=2*np.cos(2*pi*n*b)*np.exp(-pi*pi*n*n/c)
    return np.where(c>=pi,direct,np.sqrt(pi/c)*dual)

def fw(t,d):
    return sum(theta(t,6*85*.998,(r+d)/6)*theta(t,1196*.998,d-5*(r+d)/6)
               for r in range(6))

def counts(t):
    a,b=fw(t,0),fw(t,.5)
    T=np.maximum(0,a*np.prod([theta(t,l) for l in lo],axis=0)-1)
    S=b*theta(t,lo[0])*theta(t,lo[1])*theta(t,U,.5)*theta(t,V,.5)
    R=(4*pi*t)**2/np.prod(lo)
    focus=np.sqrt(np.prod([l*theta(t,l)/np.sqrt(4*pi*t) for l in hi],axis=0))
    return T,S,R*b,R*a,focus

def rule(n):
    x,w=np.polynomial.legendre.leggauss(n)
    return (x+1)*.5,w*.5

def mesh(n,end,figure):
    # Logarithmic triangular domain. T_i >= 30, even d=90 gives
    # exp[-d^2/(4eT_i)] < 4e-26 at the lower endpoint.
    x,w=rule(n)
    z=np.log(end/30)
    a=z*x[:,None]
    b=a+(z-a)*x[None,:]
    T2=30*np.exp(b)
    T1=np.broadcast_to(30*np.exp(a),b.shape)
    wt=T1*T2*w[:,None]*w[None,:]*z*(z-a)
    if figure:
        u=np.zeros((1,1,1));du=1
    else:
        y,v=rule(max(10,n//3))
        u=y[:,None,None]**2
        du=(2*y*v)[:,None,None]
    h=1+u*(1+T1/T2)
    return wt*du,T1,T2,h,u,[u*T1/h,T1/h,T2/h]

def accumulate(w,v,j,q):
    return np.array([1e6*np.sum(w*v)]+[1e3*np.sum(w*x) for x in j]+
                    [np.sum(w*q(i,k)) for i,k in positions])

def marks(w,ts,rot=0,bulk=None,broken=False,wide=False):
    """Separated wall and mixed weights in Higher.md section 2. Probe order long bulk, wall, short bulk, wall."""
    tt=sum(ts);y=sum(np.sqrt(t) for t in ts)
    legs=len(ts)
    tb=0 if bulk is None else ts[bulk]
    tw=tt-tb; yw=y-np.sqrt(tb)
    X=[];d=[];p=[];sx=[]

    for k,b in enumerate(B):
        d.extend([legs*202*[.023,4e-6][k]+13.5*y*g[k],
                  gc*(32*yw*[.0165,1e-6][k]+4e-7*tw)])
        p.extend([[.055,.24 if wide else .16][k]*(legs*202+9*b*y),
                  gc*(32*yw*[.054,.10][k]+.00035*tw)])
        X.extend([(3.25*29*y+6.75*3*b*tt)*g[k],32*tw*gc*2.45*G])
        sx.extend([910*y*1.5*g[k],0])
    A2=1.6*16*tw*gc*7e-6
    if not np.isscalar(rot):
        for k,b in enumerate(B):
            X[2*k]=(32*3.25*y+6.75*b*tt)*g[k]*rot
            X[2*k+1]=1.6*tw*gc*2.45*G*rot
        d=[np.minimum(a*rot,c) for a,c in zip(d,p)]
        A2=1.6*tw*gc*7e-6*rot
        broken=True
    if broken:
        j=[a+c for a,c in zip(X,d)]
        return accumulate(w,1,j,lambda i,k:j[i]*j[k]/2+(i%2)*(k%2)*A2)
    L=29*y*1.25e-6+16*tt*5.8e-8
    sm=.94e-6*910*y
    width=np.array([.014,.007])
    C=(29*y*(2.8*5.5e-8+3.25*(width@g))+16*tt*5*.00305*G
       +3*tt*(3.2*1.61e-10+6.75*(width@(B*g))))
    if bulk is None:
        v=C+L**2+L*C+L*sm
        j=[x+L*f+v*a for x,f,a in zip(X,sx,d)]
        W=C;M=L
    else:
        v=C+L+1.40/.94*sm+8*6.65e-8*tb+29*2.8*2.65e-7*np.sqrt(tb)
        X=[x+f for x,f in zip(X,sx)]
        j=[x+v*a for x,a in zip(X,d)]
        W=v;M=0
    def q(i,k):
        # RMS on the differentiated field and one orbital probe,
        # peak on the other. Symmetrize the two assignments.
        dc=(d[i]*p[k]+p[i]*d[k])/2
        return (X[i]*d[k]+X[k]*d[i]+X[i]*X[k]+W*dc+M*d[i]*d[k])/2+(i%2)*(k%2)*A2
    return accumulate(w,v,j,q)

def base(n,e,figure,dim,order,end):
    wt,t,s,h,u,alltimes=mesh(n,end,figure)
    wt=wt/(4*pi)**dim/(t*s)**(dim/2)
    if figure:
        ts=alltimes[1:]
        if order==2:wt=wt*(1/t+1/s)
    else:
        ts=alltimes
        wt=wt*t*h**(dim/2-3)*(h/t)**order
    return wt,t*e,s*e,u,ts


def wall(n,e,fig,mixed):
    w,t,s,u,ts=base(n,e,fig,10,1+mixed,2.4e6)
    T,S,R,C,r=counts(t)
    A,E,F,J,f=counts(s)
    from functools import partial
    mark=partial(marks,wide=(e>1.12))
    if e>1.12:w=w*np.where(ts[-1]>=3e5,7.,np.where(ts[-1]>=1e4,1.5,1.))
    w=w*kap*4/Z/D*248
    w=w*(kap*256 if mixed else lb2*30)
    v=2*np.exp(-V*V/(4*t));a=2*np.exp(-V*V/(4*s))
    def third(d): return np.exp(-u*d*d/(4*s))
    pair=T*A if fig else np.maximum(0,T*A-v*a)*third(115)+v*a*.5*third(230)
    rotor=R*A+T*F+R*F*f*f
    if not mixed:
        w=w*(2*80 if fig else 6*1200)
        raw=1e6*(w*pair).sum()
        return raw,mark(w*pair,ts),mark(w*rotor,ts,6*r)
    w=w*(1200 if fig else 2*11000)
    acc=np.zeros((3,len(names)))
    for i,tb in enumerate(ts):
        pos=i+int(fig)
        # multiplicity two in the boundary kernel; two W orderings above
        # for a sunset and one ordering per B placement for a figure
        norm=w*2/np.sqrt(4*pi*tb)
        whole=np.maximum(0,theta(tb*e,Z)-1)
        half=theta(tb*e,Z,.5)
        if pos==0:
            whole=whole/u;half=half/u
            tr1,rot1,tr2,rot2=T*A+T+A,rotor+R+F,S*E,C*E+S*J+C*J*f*f
        elif pos==1:
            tr1,rot1,tr2,rot2=(1+T)*A,rotor+F,S*A,C*A+S*F+C*F*f*f
        else:
            tr1,rot1,tr2,rot2=T*(1+A),rotor+R,T*E,R*E+T*J+R*J*f*f
        acc[0]+=mark(norm*(pair+whole*tr1),ts,bulk=i)
        acc[1]+=mark(norm*half*tr2*third(115 if pos==0 else 148),ts,bulk=i,broken=True)
        acc[2]+=mark(norm*(rotor+whole*rot1+half*rot2),ts,6*r,i)
    return acc


def bcount(t):
    T,S,R,C,r=counts(t)
    z,h=theta(t,Z),theta(t,Z,.5)
    p=np.sqrt(4*pi*t)/Z
    # Remove the zero-length fixed-locus return from the last class.
    return [T*z+(z-1)+S*h,(T+S)*p,R*z+C*h,(R+np.maximum(0,C-(4*pi*t)**2/np.prod(lo)))*p],r,z/p

def bb(n,e,fig):
    w,t,s,u,ts=base(n,e,fig,11,2,5e5 if e<1.12 else 1.5e6)
    w=w*kap**2*256**2/D*1500*(2 if fig else 6)
    a,r,_=bcount(t);c,f,z=bcount(s)
    tV=2*np.exp(-115**2/(4*t));sV=2*np.exp(-115**2/(4*s))
    y=sum(np.sqrt(a) for a in ts);tt=sum(ts)
    out=np.zeros(len(names))
    for rotated in [False,True]:
        pair=0
        for i in range(4):
            for k in range(4):
                if (i>=2 or k>=2)!=rotated: continue
                temp=a[i]*c[k]
                if not fig and not rotated:
                    near=tV*sV*(np.sqrt(4*pi*t)/Z if i else 1)*(np.sqrt(4*pi*s)/Z if k else 1)
                    temp=(np.maximum(0,temp-near)*np.exp(-115**2*u/(4*s))
                          +near*(np.exp(-187**2*u/(4*s)) if i==k else .5*np.exp(-230**2*u/(4*s))))
                if i>=2 and k>=2:temp=temp*f*f
                if i%2 and k%2:temp=temp*z
                pair=pair+temp
        j=[]
        for l,b in enumerate(B):
            fac=6*r if rotated else 1
            m=np.minimum([.022,4e-6][l]*fac,[.050,.16][l])
            j.extend([m*(len(ts)*180+12*b*y)+(260*y+8*b*tt)*g[l]*fac,0])
        out+=accumulate(w*pair,1,j,lambda i,k:j[i]*j[k]/2)
    return out


def collapse(n,e=1.15,K=.36,lo=None):
    x,w=rule(3*n)
    z=np.log(2.35e6/30)
    t=30*np.exp(x*z); y=np.sqrt(t)
    measure=w*z*kap*4/Z/D*2480/(4*pi*t)**5
    T,S,R,C,r=counts(t*e)
    H=theta(t*e,Z);m=theta(t*e,Z,.5)
    WT=T*H+(H-1)+S*m
    WR=R*H+C*m
    def integ(weight,mark,unit):return unit*np.sum(measure*weight*mark)
    bubble=30*lb2/((4*pi)**5*840)
    soft=6*bubble/t**3
    wy=marks(measure*T*soft,[t])
    wb=marks(measure*WT*t**(-4.5)*5.35/abs(gamma(-4.5)),[t],broken=True)
    wt=marks(measure*WT*t**(-4.5)*(256/2480)*45*(np.log(t)+abs(digamma(-4.5)))/abs(gamma(-4.5)),[t],broken=True)
    N=7 if K<=.12 else 23
    b=12*sqrt(N)*s0*((230+9*K*y)/(K/2)+34*3.25*y+7*t*K)
    a=2.5*gc*G*(35*y/(K/2)+12*t)
    def hard(brane,projection=1):
        u,v,p,damp=((T,R,12*K**6,np.exp(-t*((lo or K)/6)**2)) if brane else
                    (WT,WR,15*K**9,np.ones_like(t)))
        p=p*projection
        smear=((230+9*K*y)*1.6e-7+10*y*3.6e-8)/K
        single=u*smear+v*r*damp
        Q=u+v*r**2
        return np.array([integ(single,p*probe,1000) for probe in (b,a)]+
                        [integ(Q,p*probe,1) for probe in (b*b,a*a,b*a)]+
                        [integ(single,p*b*.055*(202+9*.12*y),1)])
    normal=integ(T+R*r,K**9*(100/K+20*y)*8*sqrt(N)*s0,1e3)
    return np.r_[integ(T,soft,1e6),wy[[0,1,5]],wb[[0,1,5]],wt[[0,1,5]],
                 hard(True),hard(False),normal*1.6,normal*5.35,
                 hard(False, K*y)]


def reflected(n,shift):
    """Three shrinking reflected pairs. Return costs per tangent direction
    and pair, seagull cost per coefficient, two vertical master costs."""
    from math import factorial as fac,comb
    R=115.
    norm=kap**2*256**2*2/Z/D*1e6
    f=norm/(4*pi)**5/pi**5.5*gamma(9.5)/R**19
    # Fourier transform of p_z^(2r) (p^2)^(4-r) with and without log
    A=[];dA=[]
    for r in range(6):
        s=4-r
        a=f*4.**s*fac(2*r)/fac(r)
        A.append(a if r==5 else 0.)
        dA.append(a*(np.log(4/R**2)+digamma(9.5)+digamma(1)) if r==5
                  else a*(-1)**(s+1)*fac(s))
    x,w=rule(n)
    y=x[:,None]*x
    ans=[]
    for j in range(3):
        for i in range(3-j):
            iso=sum(comb(3+j,k)*x**(3+j+k)*(1-x)**(3+j-k)*
                    (dA[i+k]+(np.log(x)-shift)*A[i+k]) for k in range(4+j))
            a=x[:,None]
            rem=(-y)**(2-i-j)*(a*(a-y))**(3+j)*(1-y)**(i-.5)
            endpoint=a**(6+2*j) if i+j==2 else 0.
            angular=A[5]*np.sum(w*(endpoint-rem)/x,axis=1)
            ans.append([1/6,5/24,30/120][j]*np.sum(w*abs(iso+angular)))
    sunset=.35*np.dot(ans,[4,24,19,14.4,20.4,1])
    seagull=A[5]/24*abs(np.log(4/R**2)+digamma(9.5)+digamma(5.5)-shift)
    def vertical(d):
        a=10-2*d
        # FT of |p_z|^(18-4d), at nonzero height
        scale=norm*gamma(19-4*d)*(-np.sin(2*pi*d))/(pi*Z**(19-4*d)*(4*pi)**a)
        aa=2-a/2
        return scale*np.array([gamma(3-a)*gamma(aa)**2/gamma(2*aa)/(a/2-1),
                               gamma(1-a/2)**2])
    eps=2**-17
    vz=abs((vertical(eps)+vertical(-eps))/2)
    return np.r_[ans,sunset,seagull,vz]


def btransfer(n,K,e=1.15):
    x,w=rule(3*n)
    z=np.log(4e5/30)
    t=30*np.exp(x*z); y=np.sqrt(t)
    weight=w*z*kap*128/(4*pi*t)**5.5/D*t*2*(g[0] if K<=.12 else g[1])/K
    a,r,_=bcount(t*e)
    def result(p,normal,rot):
        j=p*weight
        L=(180+12*.12*y)*.022+(260*y+8*.12*t)*g[0]
        LR=(180+12*.12*y)*.050+(260*y+8*.12*t)*g[0]*6*r
        return [1000*sum(j*(normal+rot*6*r)),sum(j*(normal*L+rot*6*r*LR))]
    return np.r_[result(8/Z*kap*128/((4*pi)**5*gamma(5))*K**10,a[0],a[2]),
                 result(kap*256/((4*pi)**5.5*gamma(5.5))*K**11,a[0]+a[1],a[2]+a[3])]


def bshort(n,K=.36,wall_l=False):
    # BW sunset with the entire bulk arc shortest, zero height,
    # no rank saving, erase D12, and pay the boundary enhancement.
    w,t,s,u,ts=base(n,1.15,False,10,2,2.4e6)
    w=w*kap**2*4/Z/D*248*256*2*11000*2/np.sqrt(4*pi*ts[0])*K*np.sqrt(ts[1])
    T,_,R,_,r=counts(t)
    S,_,F,_,f=counts(s)
    y=sum(np.sqrt(a) for a in ts)
    b=g[1]*((230+9*K*y)/(K/2)+34*3.25*y+7*sum(ts)*K)
    plain=w*T*S*b
    turned=w*(T*F+S*R+R*F*f*f)*b*6*r
    if wall_l:
        return np.sum((plain+turned)*gc*(.054*32*(y-np.sqrt(ts[0]))+
                                        .00035*(ts[1]+ts[2])))
    return np.array([1000*plain.sum(),1000*turned.sum(),
                     (plain*(3*202+9*.12*y)*.023).sum(),
                     (turned*(3*202+9*.12*y)*.055).sum()])

