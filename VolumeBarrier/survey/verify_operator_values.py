"""Regenerate the itemized estimates unless --saved, then check coverage, factors and convergence."""
import os,sys,subprocess,math
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[name]='1'
from render_values import read,val,here,table
from catalogue_values import plans
if '--saved' not in sys.argv:
    for name,sets,stem in [('catalogue_values',[(1450,5),(2200,7),(2200,9)],'catalogue'),('paired',[(1450,10),(2200,8),(2200,10),(2200,12)],'paired'),('signed_products',[(1450,8),(2200,10)],'signed')]:
        for c,n in sets:
            print('rebuilding',name,c,n,flush=True)
            with open(here/(f'{stem}-{c}-{n}.log'),'w') as f:subprocess.run([sys.executable,'-B',name+'.py',str(c),str(n)],cwd=here,stdout=f,check=True)
if '--generate-only' in sys.argv:
    assert '--saved' not in sys.argv
    raise SystemExit(0)
def data(f):
    records=list(read(f))
    assert len(records)==1274, (f, 'unexpected catalogue row count')
    assert len({tuple(r[k] for k in ('sector','d','derivatives','product','orders')) for r in records})==len(records)
    return {(r['sector'],int(r['d']),int(r['derivatives']),r['product'],tuple(map(int,r['orders'].split()))):[float(r[k]) for k in ['norm_min','norm_sad','norm_bound','raw_min','raw_sad','raw_bound']] for r in records}
a=data('catalogue-2200-9.csv');assert len(a)==1274 and set(a)=={(s,)+k for s in ('bulk','wall','plane','collar') for k in plans(s)}
for f in ('catalogue-2200-7.csv','catalogue-1450-5.csv'):
    b=data(f);assert a.keys()==b.keys()
    err=max(abs(u/v-1) if v else abs(u) for k in a for u,v in zip(a[k],b[k]))
    print(f,'largest relative difference in all columns',err)
    assert err<.015
for k,(m,s,n,p,q,t) in a.items():assert 0<=n<=t and math.isclose(m+s,n) and math.isclose(p+q,t)
x=val('static-2200-12.csv');p=val('paired-2200-12.csv',v='S')
for i,key in [(4,'Riem2'),(6,None),(8,None)]:
    assert abs(p[f'{i} metric']+p[f'{i} flux']-p[f'{i} paired'])<3e-17
    if key:
        assert math.isclose(p['4 metric'],x[key],rel_tol=1.e-11) and math.isclose(p['4 flux'],-2*x['DH2'],rel_tol=1.e-11)
    for f in ('paired-2200-10.csv','paired-1450-10.csv'):
        y=val(f,v='S');assert math.isclose(y[f'{i} paired'],p[f'{i} paired'],rel_tol=.001)
for name,key in [('1 0 0','R'),('0 1 0','H2'),('0 0 1','I'),('2 0 0','Rscalar2'),('1 1 0','R.H2'),('0 2 0','H2.H2'),('3 0 0','Rscalar3'),('0 0 2','I2')]:
    assert math.isclose(val('signed-2200-10.csv')['Rscalar^%s H2^%s I^%s'%tuple(name.split())],x[key],rel_tol=1.e-7)
for sec,d,j,w,key,factor in [('wall',4,0,'RR','Riem2',1),('wall',4,0,'RHH','Riem.HH',1),('wall',4,0,'HHHH','HH.cross',1),('wall',4,2,'HH','DH2',6),('wall',6,0,'RRR','Riem3',1),('wall',6,0,'RFF','Riem.FF',2),('collar',2,0,'KK','Knorm2(YM)',1)]:
    assert abs(x[key]*factor)<max(v[-1] for k,v in a.items() if k[:4]==(sec,d,j,w))
assert table() in (here/'Operators.md').read_text()
print('all 1274 derivative distributions and 488 printed products checked. Paired sums converge, explicit contractions agree across implementations.')
from print_values import lookup
tex=(here.parent/'paper-section/main.tex').read_text()
assert (here.parent/'paper-section/barrier-sensitivity.tex').read_text()+lookup() in tex
assert len({k[:4] for k in a})==488
print('standalone reader agrees with the fragment and all tabulated bounds')
# One Fourier component of the linear source. The degree-d monomial
# containing only the d-th derivative along one direction isolates the
# highest jet and hence the Fourier weight. Check it for all four axes.
from paired import ref,grams,basis
m=ref(2200)[0]
R,H=grams(m,'R'),grams(m,'H')
for j in range(3):
    for i in range(4):
        k=basis(2+j).index(((i,)*(2+j),))
        assert math.isclose(R[j][k,k],2,abs_tol=1.e-12)
        assert math.isclose(H[j][k,k],1,abs_tol=1.e-12)
print('linear source metric and flux weights are 2 and 1 on all four axes, at all three orders')
