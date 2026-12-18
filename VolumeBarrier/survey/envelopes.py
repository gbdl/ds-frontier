"""Numerical upper estimates per unit-norm contraction on the periodic profile.
Rules for local jets, integration by parts and the winding operator are in
Classification.md. No wave number is used in a direct (static) derivative."""
from classify import *
from winding_terms import weights
def product(a,b):
    return np.array([sum(math.comb(j,k)*a[k]*b[j-k] for k in range(j+1)) for j in range(min(len(a),len(b)))])
def power(J,a):
    # normalized K^a jets, partition derivatives into nonempty blocks
    out=np.zeros_like(J);out[0]=1
    seq=np.zeros_like(J);seq[0]=1;v=1.;Q=J.copy();Q[0]=0
    for j in range(1,len(J)):
        seq=product(seq,Q);v*=abs(a-j+1)/j;out+=v*seq
    return out
def blocks(y,K,J):
    a,h=forms(y);c,w=conn(a);f=bg(y)[4]
    s=power(J,-1/3);u=power(J,-5/6)*K**(-5/6)
    # X_i = K^{-4/3} partial_i K. Variable frame scale in taking a derivative.
    v=product(power(J,-4/3)[:-1],J[1:])
    def lin(L):return np.linalg.norm(L[0])*u[:-1]+np.linalg.norm(L[1:].reshape(4,-1),ord=2)*v
    W=lin(w);C=lin(c)
    E=lambda T:product(s[:len(T)-1],T[1:])
    # Frobenius bound, R_ij = e_i w_j-e_j w_i + [w_i,w_j] - C_ij^k w_k
    R=2*E(W)+2*product(W,W)[:-1]+product(C,W)[:-1]
    H=lin(h)/np.sqrt(6)
    F=f*K**(-2/3)*power(J,-2/3)[:3]
    B={}
    for name,d,v,r in [('R',2,R,4),('H',1,H,3),('F',2,F,2)]:
        for j in range(5-d):
            B[name,j]=v[0]
            if j<4-d:v=E(v)+(r+j)*product(W[:len(v)],v)[:-1]
    return B
def partitions(B,d,k0=0):
    items=list(B.items())
    def walk(k,n,L,a):
        if n==0:
            # Odd number of identical Cartan color directions gives no invariant here.
            if sum(v[0]=='F' for v in L)%2==0:yield L,a
            return
        for i in range(k,len(items)):
            (name,j),b=items[i];q=(1 if name=='H' else 2)+j
            if q<=n:yield from walk(i,n-q,L+((name,j),),a*b)
    yield from walk(0,d,(),1.)
def integrated(y,n):
    data={};Z=geom(y)[0][-1];unit=geom(y)[-1]
    for K,w,J in wall_grid(y,n,True):
        b=blocks(y,K,J)
        for d in (2,4,6,8):
            for L,v in partitions(b,d):
                data[L]=data.get(L,0.)+np.tensordot(w,v,axes=(0,0))
    return data
def degree(L):return sum((1 if n=='H' else 2)+j for n,j in L)
def stats(y,n,cut):
    data=integrated(y,n);Z=geom(y)[0][-1];unit=geom(y)[-1];o={}
    for L,v in data.items():
        d=degree(L);o['direct',d,L]=unit/Z*v
        # High wave derivative terms (at most four background derivatives).
        if d<=4:
            for D in (4,6,8):
                if D>=d:o['winding',D,L]=16/Z*weights(y,cut,D-d)*v
    return o
if __name__=='__main__':
    n=int(sys.argv[1]);cut=int(sys.argv[2]);m,s,_,_,B,_,_=ref(cut)
    a=stats(m,n,cut);b=stats(s,n,cut)
    with open(Path(__file__).resolve().parent/('envelopes-%d-%d.csv'%(cut,n)),'w') as f:
        z=csv.writer(f);z.writerow(['calculation','d','background','min_abs_over_B','saddle_abs_over_B','sum_over_B'])
        for k,d,L in a:
            i=(k,d,L);z.writerow([k,d,' '.join('%s%d'%q for q in L),a[i]/B,b[i]/B,(a[i]+b[i])/B])
    for k in ['direct','winding']:
        for d in (4,6,8):
            for g in (False,True):
                for nlegs in ([2,3,4] if k=='direct' else [0]):
                    ls=[((a[i]+b[i])/B,i[2]) for i in a if i[:2]==(k,d) and any(x[0]=='F' for x in i[2])==g and len(i[2])>=nlegs]
                    if ls:print(k,d,'gauge',g,'at least',nlegs,'factors',len(ls),'products, largest',max(ls))
