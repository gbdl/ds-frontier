"""Elementary rank tests used in the flat-wall discussion. The numbers are
integers. The test uses on-shell momenta tangent to the wall, including for
the two bulk legs. It is NOT a test of all supersymmetry Ward identities."""
import numpy as np
from itertools import product
from fractions import Fraction
E=np.eye(10,dtype=np.int64);eta=np.ones(10,dtype=np.int64);eta[0]=-1
# all incoming massless momenta, total zero
p=[5*E[0]+5*E[1],5*E[0]-5*E[1],-5*E[0]+3*E[1]+4*E[2],-5*E[0]-3*E[1]-4*E[2]]
assert not sum(p).any() and all((a*eta)@a==0 for a in p)
def wedge(a,b):return np.outer(a,b)-np.outer(b,a)
def pol(i,j):return E[j] if j>=3 else (-p[i][2]*E[1]+p[i][1]*E[2])
def H(i,j,k):
    z=np.einsum('a,bc->abc',p[i],wedge(pol(i,j),pol(i,k)));return z+z.transpose(1,2,0)+z.transpose(2,0,1)
def F(i,j):return wedge(p[i],pol(i,j))
def quartet(h,f):
    g=h*eta[:,None,None];L=np.einsum('abe,cde->abcd',h,h*eta,optimize=True)
    u=np.einsum('abc,abc',g,h*eta[None,:,None]*eta)
    J=np.einsum('aibj,ij->ab',L,np.diag(eta))
    U=L*eta[:,None,None,None]*eta[None,:,None,None]*eta[None,None,:,None]*eta
    h4=[u*u,np.sum(J*J*eta[:,None]*eta),np.sum(U*L.transpose(0,2,1,3))]
    f2=np.sum(f*f*eta[:,None]*eta);T=(f*eta)@f.T
    hf=[u*f2,np.sum(J*T*eta[:,None]*eta),np.einsum('abcd,ab,cd',U,f,f),np.einsum('acbd,ab,cd',U,f,f)]
    return np.array(h4),np.array(hf)
def ranktest(mixed):
    rng=np.random.default_rng(428);basis=[];piv=[];saved=[]
    for _ in range(180):
        def ff(i):return F(i,rng.integers(2,10))
        def hh(i):return H(i,*rng.choice(np.arange(2,10),2,replace=False))
        # use dense linear combinations of physical polarizations to shorten the test
        hs=[sum(hh(i) for _ in range(4)) for i in range(4)]
        fs=[sum(ff(i) for _ in range(4)) for i in range(4)]
        v=0
        for bits in product((0,1),repeat=4):
            h=sum((b*hs[i] for i,b in enumerate(bits) if not mixed or i<2),np.zeros((10,)*3,dtype=np.int64))
            f=sum((b*fs[i] for i,b in enumerate(bits) if mixed and i>=2),np.zeros((10,)*2,dtype=np.int64))
            v+=(-1)**sum(bits)*quartet(h,f)[int(mixed)]
        row=[Fraction(int(x)) for x in v]
        for b,j in zip(basis,piv):
            k=row[j];row=[x-k*y for x,y in zip(row,b)]
        if any(row):
            j=next(i for i,x in enumerate(row) if x);basis.append([x/row[j] for x in row]);piv.append(j);saved.append(v.tolist())
        if len(basis)==len(row):break
    assert len(basis)==3+int(mixed)
    print('H2F2' if mixed else 'H4','rank',len(basis),'independent rows',saved)
if __name__=='__main__':ranktest(False);ranktest(True)
