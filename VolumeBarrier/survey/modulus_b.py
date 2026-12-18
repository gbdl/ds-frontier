"""Additional even wall coordinate, retaining the exact flux constraint.
beta^2 is used as variable, so no subtraction of tiny second differences.
"""
from survey import *
def kb(y):
    (X,Y,U,V,F,W,Z),(dx,dy,dw),unit=geom(y);q=base.Q
    l=8*q/(U*V*F*Z)
    return unit*(.5*(q*79966/(X*Y*F*Z)-l*dx*dy)*16*q/(X*Y*F*Z)+2*q/Z*16/(X*Y)**2)
def run(cut):
    m,s,H,V,B,t,k=ref(cut)
    d=kb(m)
    assert abs((16*(local(m,.5)[0]-local(m)[0])-(local(m,1)[0]-local(m)[0]))/(3*d)-1)<1.e-9
    g=np.array([kb(m+v*1.e-20j).imag*1.e20 for v in np.eye(10)])
    print('cut, 1/2 Vbb',cut,d)
    for name in list(terms(m))+['reflection 3','reflection 5','reflection 7']:
        if name.startswith('L '):continue
        a=terms(m,b2=1.e-20j)[name].imag*1.e20/d if name in terms(m) else 0.
        b=-g@np.linalg.solve(H,U(name,m,cut)[1])/d
        print(name,a,b,a+b)
    # A shift in the already matched gauge kinetic coefficient is a diagnostic.
    print('matched gauge if freed',row('W matched gauge',cut,True))
if __name__=='__main__':
    for cut in (1450,2200):run(cut)
