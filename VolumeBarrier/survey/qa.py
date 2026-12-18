"""Convergence and normalization checks across independent implementations."""
from survey import *
def rows(cut):
    with open(HERE/('screen-%d.csv'%cut)) as f: records=list(csv.DictReader(f))
    out={x['name']:x for x in records}
    assert len(records)==len(out)
    for name,row in out.items():
        assert int(row['cut'])==cut
        assert all(np.isfinite(float(x)) for k,x in row.items() if k!='name' and x)
        assert all(row[k] for k in ['Umin','Usad','dBoverB','dlogvol','dKoverK'])
        assert bool(row['c_1percent'])==bool(row['c_merger'])
        if name in follow and name!='reflection 9':
            assert row['c_merger'], (cut,name,'missing continuation')
    if not out['reflection 9']['c_merger']:
        print('No verified merger for the exploratory ninth-order reflection at cutoff',cut)
    assert list(out)==list(vals(z,cut))
    return out
a,b=rows(1450),rows(2200)
assert all(bool(a[n][k])==bool(b[n][k]) for n in a for k in ('c_1percent','c_merger'))
for key in ('dBoverB','dlogvol','dKoverK','c_1percent','c_merger'):
    vals1=[(abs(float(x[key])/float(b[n][key])-1),n) for n,x in a.items() if x[key]]
    print(key,'largest relative difference between cutoffs',max(vals1))
    assert max(vals1)[0]<.002
assert all(b[n]['c_merger'] for n in follow if n!='reflection 9')
m,s,H,V,B,t,k=ref(2200)
y=origin+T@m;v,g=base.value_gradient(np.r_[y,0],base.images(2200))
assert abs(v-V)<2.e-12 and np.max(abs(T.T@g[:10]))<1.e-8
q=base.Q
for y in (m,s):
    e=terms(y)
    assert abs(e['W matched gauge']*2*pi/(geom(y)[-1]*base.tree(np.r_[origin+T@y,0])[-1]*D)-1)<1.e-10
    assert abs(e['P incident G2']*q/local(y)[5]-1)<1.e-10
print('E, B, q, t8t8 coefficient',V,B,q,T8)
# Independent proper-time check of the same 8-derivative vertex.
# (-Delta_tangent)^4 exp(-b^2/4s) = 4! s^-4 L_4^(4)(b^2/4s) exp(-b^2/4s).
for y in (m,s):
    vec,L2,weight,unit=images(y,1150)
    frac=1-vec[:,-1]**2/L2
    poly=[(-1)**j*math.comb(8,4-j)*math.gamma(8.5+j)/math.factorial(j) for j in range(5)]
    J=24*4**4*np.polynomial.polynomial.polyval(frac,poly)/(2*math.gamma(5.5)*L2**3)
    val=unit*mult11*8/geom(y)[0][-1]*np.sum(weight*L2**(-5.5)*J)
    assert abs(val/U('reflection 7',y,1150)[0]-1)<1.e-10
# The slope is an infinitesimal response. Independently solve at +1 and at
# the quoted 1% coefficient in precisely the same one-insertion potential.
def endpoints(c):
    def f(y):
        v,g=get(y,{},1,2200)
        u,j=U('reflection 7',y,2200)
        return v+c*u,g+c*j
    mm=stationary(f,m);ss=stationary(f,s)
    assert min(np.linalg.eigvalsh(hess(f,mm)))>0
    assert sum(np.linalg.eigvalsh(hess(f,ss))<0)==1
    return (f(ss)[0]-f(mm)[0]-B)/B
wall=b['reflection 7']
slope=float(wall['dBoverB'])
unit_shift=endpoints(1.)
one_percent_shift=endpoints(float(wall['c_1percent']))
print('wall slope at 0, finite change at +1, finite change at 1% coefficient',slope,unit_shift,one_percent_shift)
assert abs(unit_shift/slope-1)<1.e-5 and abs(one_percent_shift+.01)<1.e-9
print('all checks passed')
