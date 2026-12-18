"""Barrier, forced displacement and stiffness for single coefficients.
Run OPENBLAS_NUM_THREADS=1 python -B survey.py. No large KK matrix is formed.
"""
from gauge_terms import *
from scipy.linalg import null_space
import csv
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent
def vals(y,cut):
    val=terms(y)
    for p in [3,5,7,9,11]:
        # Euclidean +R(-Delta)^jR corresponds to outgoing h_p=(-1)^(j+1)*2.
        val['reflection '+str(p)]=2*(-1)**((p-3)//2+1)*spectral(y,min(1150,cut),p)[0]
    val['I2 wall loop']=ff(y,cut)
    val['RF2 grav+conversion']=sum(rf(y,cut))
    val['two winding R4']=forward(y,min(cut,1150))
    return val
def U(name,y,cut):
    # only the selected row; include links from one operator when stated.
    if name.startswith('reflection '):
        p=int(name.split()[1]);sgn=2*(-1)**((p-3)//2+1)
        v,g=spectral(y,min(1150,cut),p);return sgn*v,sgn*g
    if name=='I2 wall loop':f=lambda x:ff(x,cut)
    elif name=='RF2 grav+conversion':f=lambda x:sum(rf(x,cut))
    elif name=='two winding R4':f=lambda x:forward(x,min(cut,1150))
    else:f=lambda x:terms(x,name)[name]
    return f(y),np.array([f(y+v*1.e-20j).imag*1.e20 for v in np.eye(10)])
def row(name,cut,follow=False):
    m,s,H,V,B,t,k=ref(cut)
    v,g=U(name,m,cut);b=(U(name,s,cut)[0]-v)/B
    dy=-np.linalg.solve(H,g);S=vol@dy
    H1=hess(lambda x:U(name,x,cut),m,2.e-5)
    step=1.e-4/np.linalg.norm(dy)
    f=lambda x:get(x,{},1,cut)
    hmove=(hess(f,m+step*dy,1.e-4)-hess(f,m-step*dy,1.e-4))/(2*step)
    stiff=(t@(H1+hmove)@t)/k
    out=dict(name=name,cut=cut,Umin=v,Usad=v+B*b,dBoverB=b,dlogvol=S,dKoverK=stiff)
    if not follow:return out
    N=null_space(vol[None,:]);vdir=vol/(vol@vol)
    def fun(y,x):
        a,j=f(y);c,d=U(name,y,cut)
        return a-x*c/b,j-x*d/b # selected sign lowers initial B at unit rate
    def eq(z):
        y=z[:-1];q=z[-1];h=hess(lambda r:fun(r,q),y)
        w=np.dot(np.dot(N.T,h),vdir)
        return np.r_[fun(y,q)[1],.05/k*(np.dot(np.dot(vdir,h),vdir)-np.dot(w,np.linalg.solve(np.dot(np.dot(N.T,h),N),w)))]
    sol=root(eq,np.r_[.5*m+.5*s,1.65],tol=1.e-8,options={'eps':1.e-9})
    X=sol.x[-1];y=sol.x[:-1]
    h=hess(lambda r:fun(r,X),y)
    if not (X>0 and max(abs(eq(sol.x)))<2e-7 and min(np.linalg.eigvalsh(np.dot(np.dot(N.T,h),N)))>0 and abs(np.linalg.eigvalsh(h)[0])<2e-6):
        print('no verified fold',name,sol.fun,X,flush=True);return out
    def ends(q,m,s):
        f1=lambda r:fun(r,q)
        a=root(lambda y:f1(y)[1],m,jac=lambda y:hess(f1,y),tol=1.e-9).x
        c=root(lambda y:f1(y)[1],s,jac=lambda y:hess(f1,y),tol=1.e-9).x
        assert max(np.linalg.norm(f1(v)[1],np.inf) for v in (a,c))<3.e-8,(name,q,X)
        assert min(np.linalg.eigvalsh(hess(f1,a)))>0 and sum(np.linalg.eigvalsh(hess(f1,c))<0)==1
        return a,c,(f1(c)[0]-f1(a)[0])/B
    q=brentq(lambda x:ends(x,m,s)[2]-.99,0,.025)
    for t in [.025,.075,.14,.22,.33,.45,.56,.67,.76,.84,.91,.96,.99,.999,.99999]:
        m,s,rat=ends(t*X,m,s)
    assert max(np.linalg.norm(m-y),np.linalg.norm(s-y))<.005
    out.update(c_1percent=-q/b,c_merger=-X/b)
    return out
follow={'B (Riem2)^2','B G8','W Riem2','W R F2','W F2 squared','P incident G2','P tide2','P mismatch','L metric 4','L metric 8','reflection 3','reflection 5','reflection 7','reflection 9','reflection 11','I2 wall loop'}
if __name__=='__main__':
    cut=int(sys.argv[1]) if len(sys.argv)>1 else 1450
    with open(HERE/('screen-%d.csv'%cut),'w') as out:
        w=csv.DictWriter(out,fieldnames='name cut Umin Usad dBoverB dlogvol dKoverK c_1percent c_merger'.split())
        w.writeheader()
        for name in vals(z,cut):
            try:x=row(name,cut,name in follow)
            except AssertionError as exc:
                if name != "reflection 9": raise
                print("fold continuation failed",name,exc,flush=True);x=row(name,cut,False)
            w.writerow(x);out.flush()
            print(name,x['dBoverB'],x.get('c_merger',''),flush=True)
