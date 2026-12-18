"""Static scalars on the wall. All tensor products are in an orthonormal frame.
Full normalizations and scope are in Classification.md. ell_11=1.
Keep BLAS single threaded. Work with coefficients of the 25 different
functions on the surface, so no large grid of tensors has to be stored."""
from collar import *
from full_wall import forms,conn,keys,nx
import csv
from functools import lru_cache
from pathlib import Path
eins=np.einsum
def pair(a,b):return (a[:,None,:]*b[None,:,:]).reshape(-1,a.shape[-1])
def theta4(x,w,L,n):
    from scipy.special import eval_hermite
    T=np.empty((5,len(x),len(w)));T[:3]=theta(x,w,L,n)
    cut=w<L*.5;a=w[cut];y=x[:,None,None]+L*np.arange(-3,4)[None,None,:]
    g=L/(np.sqrt(pi)*a[:,None])*np.exp(-(y/a[:,None])**2)
    k=2*pi*np.arange(9)/L;h=np.exp(-(k[:,None]*w[~cut]/2)**2);h[1:]*=2
    for j in (3,4):
        T[j][:,cut]=(eval_hermite(j,y/a[:,None])*(-1/a[:,None])**j*g).sum(2)
        T[j][:,~cut]=np.einsum('ik,kt->it',np.exp(1j*x[:,None]*k)*(1j*k)**j,h).real
    return T
def wall_grid(y,n,jets=False):
    (X,Y,U,V,F,W,Z),_,_=geom(y)
    lengths=np.array([X,Y,U,V,Z])/2
    rules=[grid(n,L) if i<2 else rule(n,np.array([0.,L/2])) for i,L in enumerate(lengths[:4])]
    x,wt=zip(*rules)
    h,w=rule(n+2,np.arange(1.,np.ceil(np.log2(X))+2))
    r=2**h;dt=w*np.log(2)*r*r/2
    C=32*base.Q/(X*Y*U*V*Z)
    heat=theta4 if jets else theta
    T=[heat(a,r,L,n) for a,L in zip([*x,np.array([Z/4])],lengths)]
    # Integrate the positive octant, averaging each polynomial over the
    # 16 sign choices analytically. Chunks bound scratch even for n=12.
    Z0=T[4][0,0];ab=lambda i,j:pair(T[0][i],T[1][j]);uv=lambda i,j:pair(T[2][i],T[3][j])
    fns=[(),*((i,) for i in range(4)),*((i,j) for i in range(4) for j in range(i+1))]
    if jets:fns=list(itertools.chain.from_iterable(itertools.combinations_with_replacement(range(4),j) for j in range(5)))
    AB={};UV={}
    for I in fns:
        l,r=(I.count(0),I.count(1)),(I.count(2),I.count(3))
        if l not in AB:AB[l]=ab(*l)
        if r not in UV:UV[r]=uv(*r)
    w1,w2=np.outer(*wt[:2]).ravel(),np.outer(*wt[2:]).ravel()*16/np.prod(lengths[:4])
    for a0 in range(0,len(w1),48):
        sl=slice(a0,a0+48);weights=np.outer(w1[sl],w2).ravel()
        def field(*I):
            A=AB[I.count(0),I.count(1)][sl];U=UV[I.count(2),I.count(3)]
            if not I:return (-C*(np.einsum('ik,jk->ij',(A-1)*dt*Z0,U)+((U-1)*dt*Z0).sum(-1)[None,:]+(dt*(Z0-1)).sum())).ravel()
            return (-C*np.einsum('ik,jk->ij',A*dt*Z0,U)).ravel()
        K=1+field()
        if jets=="derivatives":
            yield K,weights*K**(1/3),field
            continue
        if jets:
            J=[np.ones_like(K)]
            for j in range(1,5):
                v=sum((math.factorial(j)/math.prod(math.factorial(I.count(a)) for a in set(I)))*field(*I)**2 for I in fns if len(I)==j)
                J.append(np.sqrt(v)*K**(-1-j/3))
            yield K,weights*K**(1/3),np.array(J)
            continue
        dl=[field(i)/K for i in range(4)]
        Xs=np.array([K**(-5/6),*[v*K**(-1/3) for v in dl]])
        A=np.array([Xs[i]*Xs[j] if kind=='P' else K**(-2/3)*(field(i-1,j-1)/K-dl[i-1]*dl[j-1]) for kind,i,j in keys])
        yield K,weights*K**(1/3),A
def parity(k):return sum(1<<(i-1) for i in range(1,5) if k[1:].count(i)%2)
par=np.array(list(map(parity,keys)))
def moments(y,n,cubic=True):
    _,_,_,_,f,Z,unit=bg(y)
    l=len(keys);ps=np.unique(par)
    v=np.zeros(l);M=np.zeros((l,l));I1=np.zeros(l);I2=np.zeros((l,l));C=np.zeros((l,l,l));i0=f4=0.
    blocks={p:np.flatnonzero(par==p) for p in ps}
    for K,w,A in wall_grid(y,n):
        I=f*f*K**(-4/3);w=w*unit/Z
        i0+=np.sum(w*I);f4+=np.sum(w*I**2)
        v+=np.einsum('ij,j->i',A,w);I1+=np.einsum('ij,j->i',A,w*I)
        M+=np.einsum('ik,jk->ij',A*w,A);I2+=np.einsum('ik,jk->ij',A*(w*I),A)
        if cubic:
            for p in ps:
                x=blocks[p]
                for q in ps[ps>=p]:
                    r=p^q
                    if r not in blocks or r<q:continue
                    b,c=blocks[q],blocks[r]
                    t=np.einsum('il,jkl->ijk',A[x]*w,A[b,None,:]*A[None,c,:])
                    copies=math.prod(math.factorial((p,q,r).count(h)) for h in set((p,q,r)))
                    for order in itertools.permutations((0,1,2)):
                        C[np.ix_(*[(x,b,c)[i] for i in order])]+=t.transpose(order)/copies
    v[par!=0]=I1[par!=0]=0;mask=par[:,None]!=par[None,:];M[mask]=I2[mask]=0
    return v,M,i0,I1,I2,f4,C
def coeffs(y):
    a,h=forms(y);c,w=conn(a)
    # In this file H=i_n G for the locally chosen positive z normal.
    # The profile is the same at either wall, switching H -> -H if n switches.
    A=np.zeros((nx,nx));A[0,2]=1;A[2,0]=-1 # F/sqrt(I), using tr/2
    DF=eins('piak,kb->piab',w,A)+eins('pibk,ak->piab',w,A)
    for i in range(4):DF[1+i,i]-=2*A/3
    df=eins('piib->pb',DF)
    out=[]
    for cat,i,j in keys:
        d=np.zeros((nx,5));p=np.zeros((5,5))
        if cat=='H':d[i-1,j]=d[j-1,i]=1
        else:
            p[i,j]=p[j,i]=1
            d[:4,:]=-p[1:,:]/3;d[:4,0]=-5*p[1:,0]/6
        def curvature(connection):
            u=eins('ip,pjab->ijab',d,connection)
            v=eins('piak,pq,qjkb->ijab',connection,p,connection,optimize=True)
            g=u+v
            return g-g.swapaxes(0,1)-eins('pijk,pq,qkab->ijab',c,p,connection,optimize=True)
        r=curvature(w);tp=curvature(w+.5*h);tm=curvature(w-.5*h)
        ric=eins('idib->bd',r);rr=np.trace(ric)
        f=eins('piad,pq,qdbc->iabc',w,p,h,optimize=True)
        dh=eins('ip,pabc->iabc',d,h)+f+f.transpose(0,3,1,2)+f.transpose(0,2,3,1)
        div=eins('iiab->ab',dh)
        ext=dh-dh.transpose(1,0,2,3)+dh.transpose(1,2,0,3)-dh.transpose(1,2,3,0)
        L=eins('pabm,pq,qcdm->abcd',h,p,h,optimize=True)
        J=.5*eins('aibi->ab',L);hn=np.trace(J)/3
        g1=eins('piab,pq,qiab',DF,p,DF)/2;g2=eins('pa,pq,qa',df,p,df)
        hf=eins('pabc,ab,pq,qc',h,A,p,df)
        hdf=eins('pabc,ad,pq,qbcd',h,A,p,DF)
        out.append((r,ric,rr,tp,tm,dh,div,ext,L,J,hn,g1,g2,hf,hdf))
    return A,tuple(np.array(z) for z in zip(*out))
def integrate(y,n,cubic=True):
    v,M,i0,I1,I2,f4,C=moments(y,n,cubic);A,(r,t,R,tp,tm,dh,div,ext,L,J,h,g1,g2,hf,hdf)=coeffs(y)
    flat=lambda x:x.reshape(len(keys),-1)
    dot=lambda x,y,W=M:np.sum(W*(np.einsum('ik,jk->ij',flat(x),flat(y))))
    triple=lambda x,y,z:eins('pqr,p,q,r',C,x,y,z,optimize=True)
    def trace3(X):
        # tr[X_p X_q X_r] coefficient. exploit sparsity of pairs after flattening
        X=X.reshape(len(keys),int(np.sqrt(X[0].size)),-1)
        keep=np.where(np.any(X!=0,axis=(0,1))|np.any(X!=0,axis=(0,2)))[0];X=X[:,keep][:,:,keep]
        return sum(np.sum(C[i]*np.einsum('jab,kba->jk',np.einsum('ac,jcb->jab',X[i],X),X))
                   for i in range(len(X)))
    def times_R(x):return np.sum(eins('pqr,p->qr',C,R)*(np.einsum('ik,jk->ij',flat(x),flat(x))))
    FF=np.einsum('ac,bc->ab',A,A)
    out={'R':R@v,'H2':h@v,'R+H2/2':(R+.5*h)@v,'I':i0,
       'Rscalar2':dot(R,R),'Ric2':dot(t,t),'Riem2':dot(r,r),'R.H2':dot(R,h),'Ric.J':dot(t,J),
       'Riem.HH':dot(r,L),'H2.H2':dot(h,h),'J.J':dot(J,J),'HH.cross':dot(L,L.transpose(0,1,3,2,4)),
       'DH2':dot(dh,dh)/6,'divH2':dot(div,div)/2,'dH2':dot(ext,ext)/24,
       'dH.HH':dot(ext,L),'Rplus2':dot(tp,tp),'Rminus2':dot(tm,tm),
       'Riem2-2DH2':np.sum(M*(np.einsum('ik,jk->ij',flat(r),flat(r))-np.einsum('ik,jk->ij',flat(dh),flat(dh))/3)),
       'R.I':R@I1,'Ric.T':eins('pab,ab,p',t,FF,I1),'Riem.FF':eins('pabcd,ab,cd,p',r,A,A,I1),
       'H2.I':h@I1,'J.T':eins('pab,ab,p',J,FF,I1),'HH.FF':eins('pabcd,ab,cd,p',L,A,A,I1),
       'HH.cross.FF':eins('pacbd,ab,cd,p',L,A,A,I1),'dH.FF':eins('pabcd,ab,cd,p',ext,A,A,I1),
       'DF2':g1@I1,'divF2':g2@I1,'HF.divF':hf@I1,'HF.DF':hdf@I1,'I2':f4,'t8.trF2trF2':96*f4,
       'Riem2.I':dot(r,r,I2),'DH2.I':dot(dh,dh,I2)/6,'Rplus2.I':dot(tp,tp,I2)}
    # t8 on (F,F,R,R) with Lorentz indices of the last pair contracted
    # F is unit form w.r.t. tr/2. tr(F^2)=2*(F.F) in manuscript trace.
    def t8rr(x):
        AR=eins('ab,pbcij->pacij',A,x)
        FR=eins('ab,pbaij->pij',A,x)
        return 2*(8*(2*dot(AR,AR,I2)+dot(AR,AR.transpose(0,2,1,3,4),I2))-2*(2*dot(x,x,I2)+2*dot(FR,FR,I2)))
    out.update({'t8.trFF.RR':t8rr(r),'t8.trFF.RplusRplus':t8rr(tp)})
    if cubic:out.update({'Rscalar3':triple(R,R,R),'R.Ric2':times_R(t),'R.Riem2':times_R(r),'Ric3':trace3(t),'Riem3':trace3(r),'Rplus3':trace3(tp)})
    gb=pi/2
    out.update({'Ktrace2(YM)':(2*gb/3)**2*f4,'Knorm2(YM)':58*gb**2*f4/9,
                'Ktrace2-Knorm2(YM)':-6*gb**2*f4,'K.Ric(YM)':gb*(2*out['Ric.T']-out['R.I']/3),
                'K.J(YM)':gb*(2*out['J.T']-out['H2.I']),'Ktrace.R(YM)':2*gb*out['R.I']/3,
                'Ktrace.H2(YM)':2*gb*out['H2.I']/3})
    # The exact integrated Weitzenboeck identities on the closed wall.
    e=out;err=e['DF2']+e['Ric.T']-.5*e['Riem.FF']-e['divF2']
    errH=e['DH2']+e['Ric.J']-.5*e['Riem.HH']-e['divH2']-e['dH2']
    return e,(err,errH)
if __name__=='__main__':
    c=int(sys.argv[1]) if len(sys.argv)>1 else 2200
    n=int(sys.argv[2]) if len(sys.argv)>2 else 8
    m,s,_,_,B,_,_=ref(c)
    v,i=integrate(m,n);w,j=integrate(s,n)
    print(c,n,'Weitzenboeck residuals (F,H) in barrier units',np.array(i)/B,np.array(j)/B)
    with open(Path(__file__).resolve().parent/('static-%d-%d.csv'%(c,n)),'w') as f:
        z=csv.writer(f);z.writerow(['term','Umin/B','Usaddle/B','slope'])
        for name in v:
            z.writerow([name,v[name]/B,w[name]/B,(w[name]-v[name])/B]);print(name,(w[name]-v[name])/B)
