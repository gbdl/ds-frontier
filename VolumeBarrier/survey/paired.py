"""Intrinsic HW two-wave representatives with their known relative normalization.
Use sparse coefficient arrays for exact frame differentiation of R and D H.
"""
from classify import *
from scipy import sparse as sp
# x_()=K^-5/6, x_I=K^(-len(I)/3) partial_I log K otherwise.
def weight(I):return max(1,len(I))
def mo(*a):return tuple(sorted(a,key=lambda I:(len(I),I)))
@lru_cache(None)
def basis(d):
    letters=[()]+[I for j in range(1,d+1) for I in itertools.combinations_with_replacement(range(4),j)]
    def rec(left,start,P):
        if left==0:yield P
        for j in range(start,len(letters)):
            I=letters[j]
            if weight(I)<=left:yield from rec(left-weight(I),j,P+(I,))
    return list(rec(d,0,()))
@lru_cache(None)
def diff(d,i):
    b=basis(d);B=basis(d+1);ix={x:k for k,x in enumerate(B)}
    r=[];c=[];v=[]
    for j,m in enumerate(b):
        if i>=4:continue
        r.append(ix[mo(*m,(i,))]);c.append(j);v.append(sum(-len(I)/3 if I else -5/6 for I in m))
        for k,I in enumerate(m):
            if not I:continue
            r.append(ix[mo(*m[:k],tuple(sorted(I+(i,))),*m[k+1:])]);c.append(j);v.append(1)
    return sp.csr_matrix((v,(r,c)),shape=(len(B),len(b)))
@lru_cache(None)
def times(d,p):
    b=basis(d);B=basis(d+1);ix={x:k for k,x in enumerate(B)}
    return sp.csr_matrix((np.ones(len(b)),([ix[mo(*m,() if p==0 else (p-1,))] for m in b],np.arange(len(b)))),shape=(len(B),len(b)))
def spin(A):
    if not A.any():return None
    return sum(sp.kron(sp.eye(10**i),sp.kron(sp.csr_matrix(A),sp.eye(10**(3-i)),format='csr'),format='csr') for i in range(4))
def grams(y,field):
    a,h=forms(y);_,w=conn(a);_,(r,_,_,_,_,dh,*_)=coeffs(y)
    U=r if field=='R' else dh/np.sqrt(6)
    letters=[(),(0,),(1,),(2,),(3,)]
    M=sp.lil_matrix((len(basis(2)),10000))
    for t,(kind,i,j) in enumerate(keys):
        P=mo(letters[i],letters[j]) if kind=='P' else ((i-1,j-1),)
        M[basis(2).index(P)]=U[t].ravel()
    M=M.tocsr();W={(p,i):spin(w[p,i]) for p in range(5) for i in range(10)}
    def cov(X,d,i):
        Y=diff(d,i)@X
        for p in range(5):
            if W[p,i] is not None:Y+=times(d,p)@(X@W[p,i].T)
        return Y
    L=[cov(M,2,i) for i in range(10)]
    lap=sum(cov(X,3,i) for i,X in enumerate(L))
    for p in range(5):
        for i in range(10):
            for j in range(10):
                if w[p,i,i,j]!=0:lap+=w[p,i,i,j]*(times(3,p)@L[j])
    return [(M@M.T).toarray(),sum((x@x.T).toarray() for x in L),(lap@lap.T).toarray()]
@lru_cache(None)
def parts(I):
    if not I:return [()]
    res=[]
    for p in parts(I[1:]):
        res.append(((I[0],),)+p)
        for j in range(len(p)):res.append(p[:j]+((I[0],)+p[j],)+p[j+1:])
    return res
def moment(y,n):
    _,_,_,_,_,Z,u=bg(y);B={d:basis(d) for d in (2,3,4)}
    rr={d:np.zeros((len(b),len(b))) for d,b in B.items()}
    par=lambda m:tuple(sum(I.count(i) for I in m)%2 for i in range(4))
    groups={d:[np.array([i for i,m in enumerate(b) if par(m)==p]) for p in set(map(par,b))] for d,b in B.items()}
    for K,w,field in wall_grid(y,n,'derivatives'):
        V={():K**(-5/6)};F={}
        for j in range(1,5):
            for I in itertools.combinations_with_replacement(range(4),j):
                F[I]=field(*I)/K**(1+j/3)
                V[I]=sum((-1)**(len(p)-1)*math.factorial(len(p)-1)*math.prod(F[J] for J in p) for p in parts(I))
        for d,b in B.items():
            for ix in groups[d]:
                X=np.array([math.prod(V[t] for t in b[i]) for i in ix])
                rr[d][np.ix_(ix,ix)]+=np.einsum('ik,jk->ij',X*w,X)*(u/Z)
    return rr
def data(y,n):
    mr=moment(y,n);R=grams(y,'R');G=grams(y,'H')
    return np.array([[np.sum(mr[d]*f) for f in (r,-2*g,r-2*g)] for d,r,g in zip((2,3,4),R,G)])
if __name__=='__main__':
    cut,n=map(int,sys.argv[1:]);m,s,_,_,B,_,_=ref(cut);a=data(m,n)/B;b=data(s,n)/B
    print('minimum, saddle, S. columns metric, form with sign and factor, paired. rows d=4,6,8')
    print(a,b,b-a,sep='\n')
    with open(Path(__file__).with_name('paired-%d-%d.csv'%(cut,n)),'w') as f:
        z=csv.writer(f);z.writerow(['term','Umin/B','Usaddle/B','S'])
        for i,d in enumerate([4,6,8]):
            for j,name in enumerate(['metric','flux','paired']):z.writerow([str(d)+' '+name,a[i,j],b[i,j],b[i,j]-a[i,j]])
