"""Put one signed example or absolute numerical estimate beside every product."""
from pathlib import Path
from collections import defaultdict,Counter
import csv,math,re
here=Path(__file__).resolve().parent
def read(fn):
    with open(here/fn) as f:return list(csv.DictReader(f))
def val(fn,key='term',v='slope'):return {r[key]:float(r[v]) for r in read(fn)}
def sci(x,upper=False):
    if x==0:return '0'
    if upper:
        e=math.floor(math.log10(abs(x)))-2
        x=math.ceil(x/10**e)*10**e
    a,b=('%+.2e'%x).split('e')
    return (a.lstrip('+') if upper else a)+r'\times10^{'+str(int(b))+'}'
def prod(w,j):
    b=''.join(t+('^{%d}'%k if k>1 else '') for t,k in Counter(w).items())
    return b if not j else ('D' if j==1 else 'D^{%d}'%j)+'('+b+')'
def examples():
    e=defaultdict(list)
    def put(sec,j,w,label,v):e[sec,j,w].append('$'+label+' '+r'\mapsto '+sci(v)+'$')
    b=val('screen-2200.csv','name','dBoverB')
    for j,w,t,k in [(0,'RRRR','A^2','(Riem2)^2'),(0,'RRRGG','rAg','R Riem2 G2'),(0,'RRGGGG','Ag^2','Riem2 G4'),(0,'RGGGGGG','rg^3','R G6'),(0,'GGGGGGGG','g^4','G8'),(2,'RRGG','Ah','Riem2 dG2'),(2,'RGGGG','rgh','R G2 dG2'),(2,'GGGGGG','g^2h','G4 dG2'),(4,'GGGG','h^2','(dG2)^2')]:put('bulk',j,w,t,b['B '+k])
    for k,v in val('signed-2200-10.csv').items():
        r,u,I=map(int,re.findall(r'\^(\d+)',k))
        t=' '.join(x+(('^%d'%n) if n>1 else '') for x,n in [(r'\mathcal R',r),('u',u),('I',I)] if n)
        put('wall',0,'R'*r+'H'*(2*u)+'F'*(2*I),t,v)
    a=val('static-2200-12.csv')
    for j,w,t,k in [
       (0,'RR',r'\mathrm{Ric}^2','Ric2'),(0,'RR',r'\mathrm{Riem}^2','Riem2'),
       (0,'RHH',r'\mathcal R_{ab}J^{ab}','Ric.J'),(0,'RHH',r'\mathcal R_{abcd}L^{abcd}','Riem.HH'),
       (0,'HHHH',r'J_{ab}J^{ab}','J.J'),(0,'HHHH',r'L_{abcd}L^{acbd}','HH.cross'),
       (2,'HH',r'\lVert DH\rVert^2','DH2'),(2,'HH',r'\lVert D\cdot H\rVert^2','divH2'),(2,'HH',r'\lVert dH\rVert^2','dH2'),
       (1,'HHH',r'(dH)_{abcd}L^{abcd}','dH.HH'),
       (0,'RRR',r'\mathrm{tr}(\mathrm{Ric}^3)','Ric3'),(0,'RRR',r'\mathrm{tr}(\mathrm{Riem}^3)','Riem3'),
       (0,'RFF',r'\mathcal R_{ab}T^{ab}','Ric.T'),(0,'RFF',r'\mathcal R_{abcd}\mathrm{tr}(F^{ab}F^{cd})/2','Riem.FF'),
       (0,'HHFF',r'J_{ab}T^{ab}','J.T'),(0,'HHFF',r'L_{abcd}\mathrm{tr}(F^{ab}F^{cd})/2','HH.FF'),(0,'HHFF',r'L_{acbd}\mathrm{tr}(F^{ab}F^{cd})/2','HH.cross.FF'),
       (1,'HFF',r'(dH)_{abcd}\mathrm{tr}(F^{ab}F^{cd})/2','dH.FF'),
       (2,'FF',r'\lVert DF\rVert^2','DF2'),(2,'FF',r'\lVert D\cdot F\rVert^2','divF2'),
       (0,'FFFF',r't_8(\mathrm{tr}F^2)^2','t8.trF2trF2'),
       (0,'RRFF',r'\mathcal R_{abcd}^2 I','Riem2.I'),(2,'HHFF',r'\lVert DH\rVert^2 I','DH2.I')]:put('wall',j,w,t,a[k])
    for w,t,k in [('KK',r'(\mathrm{tr} K)^2','Ktrace2(YM)'),('KK',r'K_{ab}K^{ab}','Knorm2(YM)')]:put('collar',0,w,t,a[k])
    return e
def table():
    rows=read('catalogue-2200-9.csv');groups=defaultdict(list);example=examples()
    for r in rows:groups[r['sector'],int(r['d']),int(r['derivatives']),r['product']].append(r)
    parts=[]
    for sec,title,desc in [
        ('bulk','Bulk at the first corrected order','Smooth homogeneous product, with flat external directions. The localized bulk integral is outside this estimate. Odd $G$ requires the volume tensor.'),
        ('wall','Intrinsic HW wall','The curvature is intrinsic and the derivatives tangential. For the signed terms odd in $H$ use the fixed positive $z$ normal. The independent flat two-wave information is in the paired rows above.'),
        ('plane','OM5','Split all indices, including derivative indices, according to the fixed-plane parity. Use the regular field with the free-space pole subtracted. The reference lattice is rectangular. Odd dimensions give no singlet.'),
        ('collar','HW with normal data left explicit','An alternative representation. Use the projected ambient jets of the smooth periodic field. A row containing the second fundamental form $K$ uses **only the Yang–Mills contribution** to the junction condition, $K_{ab}=(\\pi\\ell_{11}^3/2)(2T_{ab}-I\\gamma_{ab}/3)$, with the other tensors on the same incident geometry. These substitutions test pieces and do not enforce the full one-sided equations. Do not add this table to the intrinsic one.')]:
        parts+=['## '+title,'',desc,'','| $d$ | Product | Norm estimate | Literal estimate | Examples and restrictions |','|---:|---|---:|---:|---|']
        for (s,d,j,w),rr in sorted(groups.items()):
            if s!=sec:continue
            a,b=[max(float(r[k]) for r in rr) for k in ('norm_bound','raw_bound')]
            note=[]
            if s=='wall' and d==2:note.append('normal constraint and measured length')
            if s=='wall' and w in ('RR','HH') and d>=4:note.append('use paired flat response above')
            if s in ('wall','collar') and w=='FF' and d==4:note.append('matched')
            if s=='plane' and d==2:note.append('constrained flat response')
            if s=='collar' and 'K' in w:note.append('YM junction piece')
            if rr[0]['zero_on_stated_profile']:note.append(rr[0]['zero_on_stated_profile'])
            note+=example[s,j,w]
            parts.append('| %d | $%s$ | $%s$ | $%s$ | %s |'%(d,prod(w,j),sci(a,True),sci(b,True),'. '.join(note)))
        parts+=['']
    return '\n'.join(parts)
if __name__=='__main__':
    t=(here/'Operators.md').read_text()
    intro=t.split('## Bulk at the first corrected order')[0].split('## Reading the numbers')[0]
    tail='## Write out the indices'+t.split('## Write out the indices')[1]
    (here/'Operators.md').write_text(intro+(here/'Reading-the-numbers.md').read_text().rstrip()+'\n\n'+table()+'\n'+tail)
