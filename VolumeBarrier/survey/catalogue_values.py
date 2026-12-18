"""Numerical direct bounds for each field product in operators.py.
The norm columns use the convention in Reading-the-numbers.md. The raw
columns also cover a literal, unweighted index contraction including internal traces.
All absolute values are taken before the volume integral and before endpoints.
"""
from envelopes import product,power
from classify import *
import operators as op
from scipy.special import eval_hermite
from collections import Counter
N=8
def kernels(x,r,L):
    T=np.empty((N+1,len(x),len(r)));mask=r<L*.5;u=r[mask]
    a=x[:,None,None]+L*np.arange(-4,5)[None,None,:];b=a/u[:,None]
    g=L/(np.sqrt(pi)*u[:,None])*np.exp(-b*b)
    k=2*pi*np.arange(11)/L;h=np.exp(-(k[:,None]*r[~mask]/2)**2);h[1:]*=2
    for j in range(N+1):
        T[j][:,mask]=(eval_hermite(j,b)*(-1/u[:,None])**j*g).sum(2)
        T[j][:,~mask]=np.real(np.einsum('ij,jk->ik',np.exp(1j*x[:,None]*k)*(1j*k)**j,h))
    return T
@lru_cache(None)
def multi(n,axes=5):
    return [(tuple(I.count(i) for i in range(axes)),math.factorial(n)/math.prod(math.factorial(I.count(k)) for k in set(I))) for I in itertools.combinations_with_replacement(range(axes),n)]
def ingredients(y):
    (X,Y,U,V,F,W,Z),_,unit=geom(y);return np.array([X,Y,U,V,Z])/2,32*base.Q/(X*Y*U*V*Z),unit
def plane_jet(y,n):
    L,C,unit=ingredients(y)
    # Subtract the uncompactified self kernel for every t. Below r=5 the
    # nearest other image is exponentially small. Add the zero-mode piece.
    lo=5.;hi=2**(math.ceil(np.log2(max(L)))+3)
    h,w=rule(n+4,np.r_[np.log2(lo),np.arange(3,np.log2(hi)+1)])
    r=2**h;dt=w*np.log(2)*r*r/2
    T=[kernels(np.array([0.]),r,l)[:,0] for l in L]
    def value(I):
        j=sum(I);coef=np.prod([eval_hermite(a,0.)*(-1)**a for a in I])*np.prod(L)/pi**2.5
        f=np.prod([T[i][a] for i,a in enumerate(I)],axis=0)-coef/r**(5+j)-(j==0)
        integ=dt@f-coef*hi**(-3-j)/(2*(3+j))-(lo*lo/4 if j==0 else 0)
        return (j==0)-C*integ
    K=value((0,)*5);J=np.ones((N+1,1))
    for j in range(1,N+1):
        J[j]=np.sqrt(sum(p*value(I)**2 for I,p in multi(j) if not any(a%2 for a in I)))*K**(-1-j/3)
    trace=sum(value(tuple(2*(a==i) for a in range(5))) for i in range(5))
    return np.array([K]),J,trace/C
def wall_jet(y,n):
    L,C,unit=ingredients(y);X=2*L[0]
    grids=[grid(n,l) if i<2 else rule(n,np.array([0.,l/2])) for i,l in enumerate(L[:4])]
    x,wt=zip(*grids);h,w=rule(n+2,np.arange(1.,np.ceil(np.log2(X))+2))
    r=2**h;dt=w*np.log(2)*r*r/2
    T=[kernels(q,r,l) for q,l in zip([*x,np.array([L[4]/2])],L)]
    w1,w2=np.outer(*wt[:2]).ravel(),np.outer(*wt[2:]).ravel()*16/np.prod(L[:4])
    # Choose x or y as the outer chunk to cap memory. Precompute only the
    # smaller u,v kernel products. The z-odd derivatives vanish at the wall.
    uv={(a,b):pair(T[2][a],T[3][b]) for a in range(N+1) for b in range(N+1-a)}
    for begin in range(0,len(w1),96):
        sl=slice(begin,begin+96);i,j=np.unravel_index(np.arange(len(w1))[sl],(len(x[0]),len(x[1])))
        W=np.outer(w1[sl],w2).ravel()
        v=T[0][0,i]*T[1][0,j];p=T[4][0,0];b=uv[0,0]
        K=1-C*((np.einsum('ij,kj->ik',(v-1)*dt*p,b))+((b-1)*dt*p).sum(-1)[None,:]+(dt*(p-1)).sum()).ravel()
        J=np.ones((N+1,len(K)));Tj=J.copy()
        for m in range(1,N+1):
            tot=np.zeros_like(K);tan=np.zeros_like(K)
            for (a,b,c,d,e),mult in multi(m):
                if e%2:continue
                v=(-C*(np.einsum('ij,kj->ik',T[0][a,i]*T[1][b,j]*T[4][e,0]*dt,uv[c,d]))).ravel()
                tot+=mult*v*v
                if e==0:tan+=mult*v*v
            J[m]=np.sqrt(tot)*K**(-1-m/3);Tj[m]=np.sqrt(tan)*K**(-1-m/3)
        yield K,W*K**(1/3),J,Tj
def block(y,K,J,ambient):
    # 5 base + 6 fibre/tangent-to-plane dimensions in ambient, 4+6 on wall.
    a,h=forms(y);G=bg(y)[3];f=bg(y)[4];b=5 if ambient else 4
    # Norm of bracket and connection per unit exponent gradient. For the
    # 6 plane directions exponent -1/6, other base directions +1/3.
    cg=np.sqrt(2*((b-1)/9+6/36))
    s=power(J,-1/3);u=power(J,-5/6)*K**(-5/6)
    v=product(power(J,-4/3)[:-1],J[1:])
    C=np.sqrt(2)*abs(a)*u[:-1]+cg*v;W=np.sqrt(1.5)*abs(a)*u[:-1]+cg*v
    E=lambda A:product(s[:len(A)-1],A[1:])
    R=2*E(W)+2*product(W,W)[:-1]+product(C,W)[:-1]
    V=G*u[:-1]+v
    F=f*K**(-2/3)*power(J,-2/3)[:N-1]
    items=[('R',R,4),('G' if ambient else 'H',V,4 if ambient else 3)]
    if not ambient:
        items.append(('F',F,2))
        # Optionally substitute only the known YM junction term
        # K_ab=(pi/2)(2 T_ab - I g_ab/3), whose frame norm is
        # sqrt(58)/3*(pi/2)*I, I=f^2 K^(-4/3). All other jets still
        # refer to the smooth incident geometry.
        extr=np.sqrt(58)/3*pi/2*f**2*K**(-4/3)*power(J,-4/3)[:N]
        items.append(('K',extr,2))
    out={}
    for name,A,rank in items:
        for j in range(len(A)):
            out[name,j]=A[0]
            if len(A)>1:A=E(A)+(rank+j)*product(W[:len(A)],A)[:-1]
    return out
def homogeneous(y):
    a=abs(bg(y)[2]);out={}
    for name,val,rank in [('R',np.sqrt(2.75)*a*a,4),('G',bg(y)[3],4)]:
        for j in range(N-op.spec[name][0]+1):
            out[name,j]=val
            val*=a*np.sqrt((rank+j)*(rank+j+1))/2
    return out
def literals(name,j,space):
    # First take partial traces, each costing at most sqrt(space); distinct
    # tensors linked pairwise then obey generalized Cauchy-Schwarz.
    rank=sum(op.spec[name][1])
    num=(rank+j)//2 if name in 'RK' else min(j,(rank+j)//2)
    return space**(.5*num)*{'H':np.sqrt(6),'G':np.sqrt(24),'R':1.,'F':2.,'K':1.}[name]
@lru_cache(None)
def plans(sec):
    out={}
    for d in {'bulk':[8],'wall':[2,4,6,8],'plane':[2,4,6,8],'collar':range(1,9)}[sec]:
        for j,w in op.words(sec,d):
            for ds in op.dist(j,len(w)):
                if any(w[i]==w[i+1] and ds[i]>ds[i+1] for i in range(len(w)-1)):continue
                L=tuple(zip(w,ds));fac=math.prod(literals(t,k,10 if sec=='wall' else 11) for t,k in L)
                if sec=='plane' and w.count('G')%2:fac*=np.sqrt(120)
                out[d,j,w,ds]=(L,fac)
    return out
def reason(sec,j,w):
    if w.count('F')%2:return 'Cartan color'
    # At the wall the smooth incident jets have even normal parity for R,
    # odd for G. F and the separately supplied K are tangential. A tangent
    # singlet, including an epsilon_10, must have even total tangent rank.
    if sec=='collar' and (j+w.count('G'))%2:return 'reflection of incident field'
    if sec=='collar' and w=='G' and j==1:return 'antisymmetry'
    if 'K' in w and len(w)==1 and j:return 'total tangent divergence'
    if sec=='bulk' and w.count('G')%2:return 'external epsilon'
    if sec in ('bulk','wall') and len(w)==1 and j:return 'total tangent divergence'
    if sec=='wall' and j==1 and w=='RH':return 'Bianchi and Ricci symmetry'
    return ''
def add(data,sec,V,W,skip_single=False):
    for key,(L,fac) in plans(sec).items():
        if skip_single and len(L)==1 and key[0]>2:continue
        if reason(sec,key[1],key[2]):val=0.
        else:val=np.sum(W*math.prod(V[t] for t in L))
        name=(sec,)+key
        if name not in data:data[name]=np.zeros(2)
        data[name]+=[val,val*fac]
def endpoint(y,n):
    data={};L,C,unit=ingredients(y)
    add(data,'bulk',homogeneous(y),unit/4)
    K,J,trace=plane_jet(y,n)
    print('plane K, Laplacian/C, |ddK|^2',K[0],trace,(J[2,0]*K[0]**(1+2/3))**2,flush=True)
    fac=unit/(2*np.prod(L)*K)
    add(data,'plane',block(y,K,J,True),fac,skip_single=True)
    # The highest jet of the regular harmonic tide in a single-factor
    # scalar has only normal indices and must be traced. Above order two
    # this is a derivative of the constant Laplacian and vanishes exactly.
    for d in (4,6,8):
        z=J.copy();z[d]=0;v=block(y,K,z,True)
        for key,(ell,mult) in plans('plane').items():
            if key[0]!=d or len(ell)!=1:continue
            val=np.sum(fac*v[ell[0]])
            data[('plane',)+key]=np.array([val,val*mult])
    for K,W,J,Tj in wall_jet(y,n):
        iw=block(y,K,Tj,False);bw=block(y,K,J,True)
        bw.update({k:v for k,v in iw.items() if k[0] in 'FK'})
        add(data,'wall',iw,unit/(2*L[-1])*W)
        add(data,'collar',bw,unit/(2*L[-1])*W)
    return data
if __name__=='__main__':
    cut,n=map(int,sys.argv[1:]);m,s,_,_,B,_,_=ref(cut);v=endpoint(m,n);w=endpoint(s,n)
    with open(Path(__file__).with_name('catalogue-%d-%d.csv'%(cut,n)),'w') as f:
        z=csv.writer(f);z.writerow(['sector','d','derivatives','product','orders','norm_min','norm_sad','norm_bound','raw_min','raw_sad','raw_bound','zero_on_stated_profile'])
        for k in v:
            a=v[k]/B;b=w[k]/B;sec,d,j,name,ds=k
            z.writerow([sec,d,j,name,' '.join(map(str,ds)),a[0],b[0],a[0]+b[0],a[1],b[1],a[1]+b[1],reason(sec,j,name)])
    print(len(v),'rows')
