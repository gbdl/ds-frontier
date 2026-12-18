"""Independent sign and normalization checks. Standard Python only.
Periodic diagonal metrics in 11 dimensions, flat Euclidean external block.
Integrate the scalar curvature in two different ways. These numerical
regression tests supplement the general analytic proof in Bounds.md.
"""
from math import exp,sin,cos,pi,fsum
from random import Random

def dot(x,y): return fsum(a*b for a,b in zip(x,y))
def pol(x,y): return sum(x)*sum(y)-dot(x,y)

def test(seed):
    rng=Random(seed)
    def data():
        return [(rng.uniform(-.24,.24),rng.randint(1,4),rng.random())
                for _ in range(7)]
    metric,step=data(),data()
    def evaluate(data,x,n):
        # Last four flat directions have identical scale.
        out=[a*b**n*sin(b*x+c+n*pi/2) for a,b,c in data]
        return out+3*[out[-1]]
    eh,direct,warp,warp_direct=[],[],[],[]
    for i in range(512):
        x=2*pi*i/512
        A,D,DD=(evaluate(metric,x,j) for j in range(3))
        s,t=(evaluate(step,x,j) for j in range(2))
        j=exp(sum(A))
        # radial x plus ten other legs
        b,db=-sum(s),-sum(t)
        grad=db**2+dot(t,t)+2*sum(d*d*(b-v)**2 for d,v in zip(D,s))
        div=db+sum(d*(b-v) for d,v in zip(D,s))
        radial=[-(q+d*d) for q,d in zip(DD,D)]
        dv=[d*v for d,v in zip(D,s)]
        riem=2*b*dot(radial,s)-pol(dv,dv)
        eh.append(j*(grad-2*div**2-2*riem)/8)
        # Exact ADM formula from integrating radial second derivatives.
        direct.append(-j/2*(pol(t,t)/4-b*pol(D,t)+b*b*pol(D,D)/2))
        p,dp=s[-1],t[-1]
        scalar=2*sum(radial)-pol(D,D)
        warp.append(j*(-p*p*scalar+4*p*D[-1]*dp-1.5*dp**2))
        ext=6*[0]+4*[dp]
        warp_direct.append(-j/2*(pol(ext,ext)/4+2*p*pol(D,ext)+2*p*p*pol(D,D)))
    return max(abs(fsum(a)-fsum(b))/512 for a,b in [(eh,direct),(warp,warp_direct)])

if __name__=='__main__':
    error=max(test(i) for i in range(12))
    assert error<1e-12
    print("Largest integrated second-variation discrepancy",error)
