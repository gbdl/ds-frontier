"""Two sample bosonic gauge insertions. See notes for what is held fixed."""
from winding_terms import *
def rf(y,cut):
    # coefficient of -ell^5/(4 kappa^2) int R_abcd tr F^ab F^cd
    # linear in new vertex, quadratic in uniform magnetic field,
    # leading flat translated graviton winding. Includes minimal h-A mixing.
    (X,Y,U,V,F,W,Z),_,unit=geom(y)
    I=(2*pi/(X*U))**2*2/3
    vec,L2,m,_=images(y,cut);aa=vec[:,-1]**2;uu=vec[:,0]**2
    # G11=Gamma(4.5)/(4 pi^5.5) L^-9. q^2 -> d_a^2 and q_x^2+q_u^2 -> -(d_x^2+d_u^2)
    w=unit*kap*8/Z*m*math.gamma(4.5)/(4*pi**5.5)*L2**(-5.5)
    E=(18-99*uu/L2)*2*I
    Q=(-9+99*aa/L2)*4*I
    return (np.sum(w*((-3*44/9-11/18)*E+11/36*Q)),np.sum(w*4*44/9*E))
def ff(y,cut):
    # -ell^7/(4 kappa^2) int I^2. Wall gauge boson only, periodic short translations.
    (X,Y,U,V,F,W,Z),(_,_,dw),unit=geom(y)
    I=(2*pi/(X*U))**2*2/3
    u,v=np.indices((math.ceil(cut/160)+1,math.ceil(cut/105)+1))
    n=(u*158)**2+(v*106)**2;uv2=(u*U)**2+(v*V)**2;signs=(1+(u!=0).astype(int))*(1+(v!=0).astype(int))
    tot=0.
    for s in range(math.ceil(cut/81)+1):
        for t in range(math.floor(5*s/6-cut/1150),math.ceil(5*s/6+cut/1150)+1):
            d=n+(81*s)**2+(1150*(t-5*s/6))**2;j=(d>0)&(d<=cut**2)
            l=uv2[j]+(s*W)**2+(F*(t-5*s/6)+dw*s*W)**2
            tot+=(2 if s else 1)*np.sum(signs[j]*(16-80*(U*u[j])**2/l)*l**(-5))
    return unit*kap*4/Z*math.gamma(4)/(4*pi**5)*I/pi*tot
def check():
    # Check polarization sum v_i h_ij h_jk v_k and B contraction by random Cartesian projectors.
    n=9
    hs=[]
    for i in range(n):
        for j in range(i):
            h=np.zeros((n,n));h[i,j]=h[j,i]=1/np.sqrt(2);hs.append(h)
    for i in range(1,n):
        h=np.zeros(n);h[:i]=1;h[i]=-i;hs.append(np.diag(h/np.linalg.norm(h)))
    rng=np.random.default_rng(43);b=rng.standard_normal((n,n));b-=b.T.copy()
    assert len(hs)==44
    assert np.allclose(sum(h@h for h in hs),44/9*np.eye(n))
    assert np.allclose(sum(-.5*np.einsum('ij,kl,ik,jl',b,b,h,h,optimize=True) for h in hs),11/36*np.sum(b**2))
if __name__=='__main__':
    check()
    for cut in [1450,2200]:
        m,s,_,_,B,_,_=ref(cut)
        print(cut,'RF^2 grav contact, mixed gauge exchange',*( (np.array(rf(s,cut))-rf(m,cut))/B))
        print(cut,'I^2 wall winding',(ff(s,cut)-ff(m,cut))/B)
