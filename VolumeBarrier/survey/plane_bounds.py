"""Size of the applied fields at an OM5. Leading linear tide, uniform nil
geometry and applied flux only. All self fields have been subtracted."""
from leading import *
def values(y):
    (X,Y,U,V,F,W,Z),_,unit=geom(y)
    a=4*F/(X*Y);p=unit*16/(X*Y*U*V*Z);e2=tide2(U,V,Z,48)
    G=np.sqrt(terms(y)['P incident G2']/p)
    # Linear, harmonic 5-brane field. Frobenius R^2=2|ddK|^2, form DG^2=|ddK|^2.
    r=np.sqrt(2*e2)+np.sqrt(11/4)*a*a
    g=np.sqrt(e2)+np.sqrt(terms(y)['W dH2']*Z/unit)
    return {k:p*v for k,v in {'R R':r*r,'R DG':r*g,'DG DG':g*g,'R GG':r*G**2,'DG GG':g*G**2,'G4':G**4}.items()}
if __name__=='__main__':
    for c in (1450,2200):
        m,s,_,_,B,_,_=ref(c);a=values(m);b=values(s)
        for k in a:print(c,k,(a[k]+b[k])/B)
