"""Test the principal quadratic symbols as exact polynomial identities.

Work on ALL components. Add the squared contraction with q, which
vanishes on the transverse slice, to the squared wedge with q.
Each Gram entry is quadratic in q, so coordinate vectors and their
pairwise sums suffice. No numerical polarizations or random sampling.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'xy_fibre'))
from verify import basis, combinations, dot, column, wedge, dual, gram

def contract(q,indices):
    return {indices[:j]+indices[j+1:]:(-1)**j*q[i,]
            for j,i in enumerate(indices) if (i,) in q}

def probes(n):
    for r in (1,2):
        for inds in combinations(range(n),r):
            yield {(i,):1 for i in inds}

for q in probes(5):
    q2=dot(q,q)
    cols=[(column(q,()),q2)]  # eta
    for ids in combinations(range(7),3):
        f=wedge(q,{ids:1})
        tag=tuple(i for i in ids if i>=5)
        horiz={tuple(i for i in a if i<5):v for a,v in f.items()}
        if len(tag)<2: horiz=dual(horiz,5)
        col=column(horiz,tag)|column(contract(q,ids),'c divergence')
        cols.append((col,q2))
    for fibre in (5,6):
        for i in range(5):
            col=column(wedge(q,basis[i]),(fibre,))
            col.update(column(contract(q,(i,)),('w divergence',fibre)))
            cols.append((col,q2))
    gram(cols)

# Wall: sqrt(2) Pi_minus on horizontal curls, identity on mixed.
# The difference from the ordinary Gram matrix is -<f,*g>.
for q in probes(4):
    cols=[]
    for i in (0,1,2,3,5,6):
        f=wedge(q,basis[i])
        for g in [wedge(q,basis[j]) for j in range(4)]:
            assert dot(f,dual(g,4))==0
        cols.append((column(f,'curl')|column(contract(q,(i,)),'div'),dot(q,q)))
    gram(cols)
print("General five-direction bulk and four-direction wall Gram tests passed.")
