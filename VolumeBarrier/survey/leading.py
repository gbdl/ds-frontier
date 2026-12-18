"""Additional amplitudes, compactification matrix elements, and matching tests.
See Classification.md for which backgrounds and which diagrams each row uses."""
from classify import *
from reflection import radial
from winding_terms import images,kap
from scipy.special import jv
@lru_cache(None)
def t8pair(d):
    i,j=np.triu_indices(d,1);b=np.zeros((len(i),d,d));b[np.arange(len(i)),i,j]=1
    b=b-b.transpose(0,2,1)
    ab=b[:,None]@b[None,:];t=eins('abii->ab',ab)
    tr4=eins('abij,cdji->abcd',ab,ab)
    t2=t[:,:,None,None]*t[None,None,:,:]
    sym=lambda x:x+x.transpose(0,2,1,3)+x.transpose(0,3,2,1)
    # tr ABCD, ACBD, ACDB (=ABDC). ABCD and ADCB are equal.
    return i,j,8*(tr4+tr4.transpose(0,2,1,3)+tr4.transpose(0,1,3,2))-2*sym(t2)
def t8t8tensor(*args):
    i,j,t=t8pair(len(args[0]));q=t
    for r in args:
        mat=r[i[:,None],j[:,None],i,j]
        q=np.tensordot(q,mat,axes=(0,0))
    return np.sum(t*q)
def bulk(y):
    _,(r,_,_,tp,tm,dh,*_)=coeffs(y)
    r,u,v=[z[0,:6,:6,:6,:6] for z in (r,tp,tm)]
    v0=v.copy();d=(u-v)/2;m=(u+v)/2-r
    # Homogeneous G alone need not be closed. Explicitly average both torsion signs.
    a=bg(y)[2]
    assert abs(t8t8tensor(r,r,r,r)/(T8*a**8)-1)<1e-12
    q=0.;out={}
    for i in range(5):
        for j in range(0,5-i,2):
            k=4-i-j
            v=math.factorial(4)/(math.factorial(i)*math.factorial(j)*math.factorial(k))*t8t8tensor(*([r]*i+[d]*j+[m]*k))
            out['t8t8 R%d DH%d (HH)%d'%(i,j,k)]=v;q+=v
    total=(t8t8tensor(u,u,u,u)+t8t8tensor(v0,v0,v0,v0))/2
    assert abs(total/q-1)<2.e-13
    out['t8t8 (R+DH)^4']=(t8t8tensor(*([r+d]*4))+t8t8tensor(*([r-d]*4)))/2;out['t8t8 torsion^4']=total
    return {n:z*geom(y)[-1]/4 for n,z in out.items()}
def e8(y,cut,order):
    (X,Y,U,V,F,W,Z),(_,_,dw),unit=geom(y)
    u,v,t,s,n,m=wind(cut);A=n*Z;B=np.sqrt((U*u)**2+(V*v)**2+(F*t+dw*W*s)**2+(W*s)**2)
    p,w=radial(order);ans=np.zeros(5)
    for l in range(0,len(A),30):
        ix=slice(l,l+30);q=p/A[ix,None];x=B[ix,None]*q
        # -4 n h_9 q^9 in image multiplier. h_11 continues with opposite sign.
        wt=unit*(4*n*m/A**11)[ix,None]*w*jv(4,x)/x**4*q**9
        log=(-31*pi**4/(1680*pi))*np.log(q**2)
        ans+=[wt.sum(),np.sum(wt*log),np.sum(wt*log*(-q**2)/(2*pi)),np.sum(-wt*q**2),np.sum(wt*q**2)]
    return ans
def plane(y,cut):
    (X,Y,U,V,F,W,Z),_,unit=geom(y)
    vec,r2,m,unit=images(y,cut);t=(vec[:,2]**2+vec[:,3]**2)/r2
    # Δ_parallel^2 G. Six plane tangent coordinates (four external plus two fibre).
    d=6;poly=d*(d+2)-26*(d+2)*t+195*t*t
    # Same answer by differentiating in the five transverse directions (harmonicity).
    tt=1-t
    assert np.allclose(poly,5*7-26*7*tt+195*tt**2)
    J=math.gamma(4.5)/(4*pi**5.5)*9*11*sum(m*r2**(-6.5)*poly)
    # TT amplitude normalized by O = RT_ijkl^2 - 2 RT_ij^2 + ...
    # O[TT] = q_parallel^4 h^2/2. <hh>=4 kappa^2 G. second image from stabilizer.
    return unit*256*kap*(64/(X*Y*U*V*Z))*J
def geom_plane(y):
    # homogeneous sectional curvatures plus an incident linear harmonic tide. No self pole.
    (X,Y,U,V,F,W,Z),_,unit=geom(y)
    a=4*F/(X*Y); fac=unit*16/(X*Y*U*V*Z)
    coords,mult=images3(48)
    r2=coords*np.array([U*U,V*V,Z*Z])[:,None];r=r2.sum(0);h=3*pi*mult*r**(-2.5)
    E=h.sum();tide=tide2(U,V,Z,48)
    # R_aibj (a,b tangent) from K^{-1/3} = +E_ij delta_ab/6
    # nil fibre gives +a^2/4 on x and y. R_T and R_N vanish here.
    return {'OM grav tide':2*fac*tide,'OM grav mixed':2*fac*E*a*a,'OM grav nil':fac*a**4/4}
def extra(y,cut,order):
    x=bulk(y);x.update(geom_plane(y));x['OM 4der translation']=plane(y,cut)
    h9,log9,log11,h11,_=e8(y,min(cut,850),order)
    for k,v in [(9,h9),(11,h11)]:
        assert abs(v/spectral(y,min(cut,850),k)[0]-1)<.001,(k,v,spectral(y,min(cut,850),k)[0])
    x['E8 log p9 (matched)']=log9;x['E8 log p11 (form factor)']=log11
    return x
if __name__=='__main__':
    c=int(sys.argv[1]) if len(sys.argv)>1 else 2200
    o=int(sys.argv[2]) if len(sys.argv)>2 else 440
    m,s,_,_,B,_,_=ref(c);v=extra(m,c,o);w=extra(s,c,o)
    with open(Path(__file__).resolve().parent/('leading-%d-%d.csv'%(c,o)),'w') as f:
        z=csv.writer(f);z.writerow(['term','Umin/B','Usaddle/B','slope'])
        for name in v:z.writerow([name,v[name]/B,w[name]/B,(w[name]-v[name])/B]);print(name,(w[name]-v[name])/B)
