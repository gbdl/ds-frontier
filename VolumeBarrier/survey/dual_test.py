"""Comparison to a specific ten-dimensional four-derivative expression, not
a matching of an eleven-dimensional boundary. See Classification.md."""
import classify as cl
from classify import *
def cs_matrix(y):
    a,h=forms(y);c,w=conn(a)
    # omega^L_{ijk}=tr[omega_[i d_j omega_k] + 2/3 omega_[i omega_j omega_k]]
    # = Asym tr[omega_i (R_jk/2 - omega_j omega_k/3)].
    # combine H and omega_i first: both linear in X.
    left=[];right=[]
    for cat,i,j in keys:
        d=np.zeros((nx,5));p=np.zeros((5,5))
        if cat=='H':d[i-1,j]=d[j-1,i]=1
        else:
            p[i,j]=p[j,i]=1;d[:4,:]=-p[1:,:]/3;d[:4,0]=-5*p[1:,0]/6
        u=eins('ip,pjab->ijab',d,w)
        v=eins('piak,pq,qjkb->ijab',w,p,w,optimize=True)
        g=u+v
        r=g-g.swapaxes(0,1)-eins('pijk,pq,qkab->ijab',c,p,w,optimize=True)
        left.append(eins('pijk,pq,qiab->jkba',h,p,w,optimize=True).ravel())
        right.append((.5*r-v/3).ravel())
    return np.einsum('ik,jk->ij',left,right)
def evaluate(y,n,pure):
    fn=cl.forms
    def f(x):
        a,h=fn(x);h[0]=0;return 0.,h
    try:
        if pure:cl.forms=globals()['forms']=f
        M=moments(y,n,False)[1];cs=np.sum(M*cs_matrix(y));z,_=integrate(y,n,False)
        # CST 5.8,5.9 tilde H = +/- H/2, overall -8 (TT normalized).
        even=2*z['Riem2']-4*z['Ric2']-2*z['Ric.J']-2*z['DH2']+z['HH.cross']/12
        odd=z['dH.HH']/4-4*cs
        return np.array([even,z['dH.HH']/4,-4*cs,even+odd,even-odd])
    finally:cl.forms=globals()['forms']=fn
if __name__=='__main__':
    c=int(sys.argv[1]);n=int(sys.argv[2]);m,s,_,_,B,_,_=ref(c)
    for pure in (True,False):
        a=evaluate(m,n,pure)/B;b=evaluate(s,n,pure)/B
        print('pure profile only',pure,'even, DHHH, CS, sum(+), sum(-)')
        print('minimum',a,'saddle',b,'S',b-a)
