"""Four-point bulk symbol on two slow fields, two legs on one winding.
Only the four wave derivatives on the two hard legs, in the stated curvature
representative. Terms with more background fields are not fixed by this test."""
from leading import *
def derivative4(y,cut):
    b,l2,m,_=images(y,cut);v=np.zeros((len(b),11));v[:,[2,3,4,5,6]]=b/np.sqrt(l2[:,None])
    w=m*l2**(-6.5)*math.gamma(4.5)/(4*pi**5.5)
    A=np.zeros((11,)*4)
    for I in itertools.combinations_with_replacement(range(11),4):
        if any(I.count(k)%2 for k in [2,3,6]) or (I.count(4)+I.count(5))%2:continue
        d0=sum(int(I[0]==I[j] and I[[k for k in (1,2,3) if k!=j][0]]==I[[k for k in (1,2,3) if k!=j][1]]) for j in [1,2,3])
        z=99*d0*w.sum()
        for i,j in itertools.combinations(range(4),2):
            if I[i]!=I[j]:continue
            a,h=[I[k] for k in range(4) if k!=i and k!=j]
            z-=1287*(w*v[:,a]*v[:,h]).sum()
        z+=19305*(w*v[:,I[0]]*v[:,I[1]]*v[:,I[2]]*v[:,I[3]]).sum()
        for p in set(itertools.permutations(I)):A[p]=z
    assert np.max(abs(np.einsum('iijk->jk',A)))<1.e-11*np.max(abs(A))
    return A
def wave(y,cut):
    _,(r,_,_,tp,tm,dh,*_)=coeffs(y)
    # indices x,y,u,v,t,s,z, then four external
    R=np.zeros((11,)*4);R[:6,:6,:6,:6]=r[0,:6,:6,:6,:6]
    DG=np.zeros((11,)*5);DH=dh[0,:6,:6,:6,:6]
    DG[:6,6,:6,:6,:6]=DH;DG[:6,:6,6,:6,:6]=-DH.transpose(0,1,2,3)
    DG[:6,:6,:6,6,:6]=DH;DG[:6,:6,:6,:6,6]=-DH
    assert np.allclose(DG,-DG.swapaxes(1,4),atol=1e-26)
    A=derivative4(y,cut)
    r2=eins('abcd,aibj,cidj',A,R,R,optimize=True)
    g2=eins('abcd,abijk,cdijk',A,DG,DG,optimize=True)/6
    # At k_z=0, generalized curvature gives precisely the same polynomial.
    rng=np.random.default_rng(194);v=rng.normal(size=11);v[6]=0;v[10]=0
    v=v.astype(complex);v[10]=1j*np.linalg.norm(v)
    M=(tp[0]-tm[0])/2
    # Closure is unnecessary for the high boost-weight projection:
    # k^a k^b (D_a H_i b j - D_i H_a b j)/2 = D_k H_i k j/2.
    i=[0,1,2,3,4,5,7,8,9,10];u=v[i]
    X=eins('a,b,aibj->ij',u,u,M);Y=eins('a,b,abijk->ijk',v,v,DG)
    assert abs(np.sum(X*X)/(np.sum(Y*Y)/12)-1)<1e-10
    return .5*256*kap*geom(y)[-1]*768*np.array([r2,.5*g2])
def check_t8():
    # Analytic continuation of two opposite hard momenta. Test the t8 tensor
    # identity directly with a null k, arbitrary slow antisymmetric pairs and
    # a normalized transverse traceless polarization.
    d=6;i,j,t=t8pair(d);k=np.array([1,1j,0,0,0,0]);e=np.eye(d)[2:]
    w=k[None,i]*e[:,j]-k[None,j]*e[:,i]
    rng=np.random.default_rng(384);b=rng.normal(size=(len(i),len(i)))
    h=rng.normal(size=(4,4));h=h+h.T;h-=np.eye(4)*np.trace(h)/4
    r=w.T@h@w/2
    actual=t.copy()
    for mat in (r,r,b,b):actual=np.tensordot(actual,mat,axes=(0,0))
    val=np.sum(t*actual);p=w@b@w.T
    assert abs(val/(64*np.sum(h*h)*np.sum(p*p))-1)<1.e-12
if __name__=='__main__':
    check_t8()
    for cut in (900,1450,2200):
        m,s,_,_,B,_,_=ref(cut)
        a=wave(m,cut)/B;b=wave(s,cut)/B
        print(cut,'Rk^2, |DkGk|^2/2: min, saddle, S, sum (per c)',a,b,b-a,(b-a).sum())
