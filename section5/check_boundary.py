"""Half-space kernels and size of the boundary projection. See Boundary.md."""
from two_loop import *
from scipy.integrate import quad

def kernels():
    for p in (.02, .12, .36):
        def green(z):
            return np.exp(-p*z)/p
        for m in (0, .12, .36):
            val=quad(lambda z: np.cos(m*z)*green(z),0,np.inf,limit=400)[0]
            np.testing.assert_allclose(val,1/(p*p+m*m),rtol=1e-7)
        for z in (0,7,30):
            heat=quad(lambda x:2*np.exp(-p*p*x*x-z*z/(4*x*x))/sqrt(pi),0,np.inf)[0]
            np.testing.assert_allclose(heat,green(z),rtol=1e-6)
        # Odd Green function with two normal derivatives, after local subtraction
        dn=2/pi*quad(lambda l:-p*p/(l*l+p*p),0,np.inf)[0]
        np.testing.assert_allclose(dn,-p)
    b=quad(lambda x:(x*(1-x))**3,0,1)[0]/6
    np.testing.assert_allclose(b,1/840)
    return kap*248*b/(2*(4*pi)**5)

def costs(v):
    U,A,M=v[2:5]
    return v[:2]+2*np.array([[U,M],[M,A]])@np.array([7,.85])

def additional_LH(n,K,lo):
    # Positive one-hard/one-long orbital tests, with both orders of mixing.
    x,w=rule(3*n)
    z=np.log(2.35e6/30)
    t=30*np.exp(z*x); y=np.sqrt(t)
    measure=w*z*kap*4/Z/D*2480/(4*pi*t)**5
    T,S,R,C,r=counts(t*1.15)
    H=theta(t*1.15,Z); m=theta(t*1.15,Z,.5)
    N=7 if K<=.12 else 23
    smear=((230+9*K*y)*1.6e-7+10*y*3.6e-8)/K
    hard=[12*sqrt(N)*s0*((230+9*K*y)/(K/2)+34*3.25*y+7*t*K),
          2.5*gc*G*(35*y/(K/2)+12*t)]
    long=[.055*(202+9*.12*y),gc*(.054*32*y+.00035*t)]
    YY=measure*12*K**6*(T*smear+R*r*np.exp(-t*((lo or K)/6)**2))
    BW=measure*15*K**9*((T*H+H-1+S*m)*smear+(R*H+C*m)*r)
    return np.array([[np.sum(d*h*l) for l in long for h in hard]
                     for d in (YY,BW,BW*K*y)])

def inspect(n,K,tt,lo=None):
    v=collapse(n,K=K,lo=lo)
    YY=v[10:16]
    BW=v[16:22]
    power=(256/2480)*tt*abs(np.log(K*K))/15
    pole=power*v[24:]
    lh=additional_LH(n,K,lo)
    lh[2]*=power
    np.testing.assert_allclose(lh[:,0],[YY[-1],BW[-1],pole[-1]],rtol=1e-6)
    # Unlike the undamped BW test, the YY rotation term need not be monotone.
    return costs(YY)+costs(BW)+[v[22]+.02,0],costs(pole), YY[2:5]+BW[2:5],pole[2:5],lh[0]+lh[1],lh[2]

def show(s,v):
    print(s,*(f"{x:.6g}" for x in v))

def test():
    tt=kernels()
    print("[Calculated here] Even and odd kernels, cosine integral and TT log moment")
    show("TT coefficient", [tt])
    a=inspect(48,.36,tt)
    for x,y in zip(a,inspect(32,.36,tt)): np.testing.assert_allclose(x,y,rtol=.001)
    j,dj,q,dq,m,dm=a
    show("Hard slopes including displacement before adding projection",j)
    show("Per TT unit: force",dj)
    show("Per TT unit: HH costs",dq)
    show("Per TT unit: LH costs BH BR AH AR",dm)
    show("Force budget exhausted at TT multiples",([.4,.074]-j)/dj)
    # Recompute the broadened separated YY and BW (including rotations).
    broad=sum(sum(wall(48,1.15,fig,False)[1:])+sum(wall(48,1.15,fig,True))
              for fig in (False,True))
    x,w=rule(144)
    z=np.log(2.35e6/30);t=30*np.exp(z*x);y=np.sqrt(t)
    T,S,R,C,r=counts(1.15*t)
    v=w*z*kap*4/Z/D*2480/(4*pi*t)**5 * (T+r*R)*1.6*.36**9*(100/.36+20*y)*g[1]
    normal=[sum(v*.055*(202+9*.12*y)),sum(v*gc*(.054*32*y+.00035*t))]
    hnormal=np.array([sum(v*.24*(202+9*.36*y)),0,sum(v*gc*(.10*32*y+.00035*t))])
    show("Extra short orbital test on the normal transfer, HH RR HR",hnormal)
    ah=bshort(48,wall_l=True)
    show("Normal insertion BH AH and shortest bulk arc AH", [*normal,ah])
    fixed=broad[[8,10,11,9]]+[.002+normal[0],0,normal[1]+ah,0]
    for f in (1,8):
        show(f"{f} TT units: force",j+f*dj)
        show(f"{f} TT units: HH tangent costs",q+f*dq)
        show(f"{f} TT units: LH tangent costs BH BR AH AR",m+f*dm)
        lh=fixed+m+f*dm
        hh=broad[12:15]+q+f*dq
        show(f"{f} TT units: tested LH subtotal BH BR AH AR",lh)
        show(f"{f} TT units: tested HH subtotal",hh)
        assert np.all(j+f*dj<[.40,.074]) and np.all(lh<[.021,.019,.019,.016])
        assert np.all(hh<[.042,.026,.024])
    # Positive-monomial envelope. For the decreasing Gaussian in YY use
    # the left end. All other products increase, including K^n |log K^2|.
    maxj=np.zeros(2);maxlh=np.zeros(4);maxhh=np.zeros(3)
    grid=np.linspace(.12,.36,61)
    for lo,hi in zip(grid,grid[1:]):
        j,dj,q,dq,m,dm=inspect(32,hi,tt,lo)
        maxj=np.maximum(maxj,j+8*dj)
        maxlh=np.maximum(maxlh,fixed+m+8*dm)
        maxhh=np.maximum(maxhh,broad[12:15]+q+8*dq)
    show("Band envelope for tested terms, 8 TT units: force",maxj)
    show("Band envelope for tested terms, 8 TT units: LH",maxlh)
    show("Band envelope for tested terms, 8 TT units: HH",maxhh)
    assert np.all(maxj<[.40,.074]) and np.all(maxlh<[.021,.019,.019,.016])
    assert np.all(maxhh<[.042,.026,.024])
    show("Two-short envelope including the extra normal orbital test",maxhh+hnormal)
    assert np.all(maxhh+hnormal<[.042,.026,.024])
    print("[Estimated by EFT] Power weights and coefficient multiples. See Boundary.md.")

if __name__=="__main__":
    test()

