"""Signed scalar examples in the normalization of the section."""
from classify import *
def values(y,n):
    _,_,a,g,f,Z,unit=bg(y);out={}
    for K,w,field in wall_grid(y,n,'derivatives'):
        v=K**(-8/3)*sum(field(i)**2 for i in range(4));u=K**(-5/3)
        R=-.5*(v+a*a*u);H=v+g*g*u;I=f*f*K**(-4/3)
        for d in (2,4,6,8):
            for numF in range(d//4+1):
                for numR in range((d-4*numF)//2+1):
                    numH=(d-4*numF)//2-numR
                    name='Rscalar^%d H2^%d I^%d'%(numR,numH,numF)
                    out[name]=out.get(name,0.)+unit/Z*(np.dot(w,R**numR*H**numH*I**numF))
    return out
if __name__=='__main__':
    cut,n=map(int,sys.argv[1:]);m,s,_,_,B,_,_=ref(cut);v=values(m,n);w=values(s,n)
    with open(Path(__file__).with_name('signed-%d-%d.csv'%(cut,n)),'w') as f:
        z=csv.writer(f);z.writerow(['term','Umin/B','Usaddle/B','slope'])
        for name in v:z.writerow([name,v[name]/B,w[name]/B,(w[name]-v[name])/B])
