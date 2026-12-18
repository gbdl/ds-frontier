"""Exact unweighted symbol and projector checks. Standard Python only."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'xy_fibre'))
from verify import gram, dot, column, wedge, dual, basis, combinations, product

def test(x,y,z):
    q={(0,):x,(1,):y,(4,):z}
    q2=dot(q,q)
    # Orthogonal to q and each other. At the normal pole complete by hand.
    if x or y:
        cross={(0,):-y,(1,):x}
        third={(0,):x*z,(1,):y*z,(4,):-x*x-y*y}
    else:
        cross,third=basis[:2]
    horizontal=[cross,third,basis[2],basis[3]]
    perp=horizontal+basis[5:]
    gram([(v,dot(v,v)) for v in perp+[q]])
    cols=[(column(q,()),q2)]
    for a,b,d in combinations(perp,3):
        c=wedge(wedge(a,b),d)
        dg=wedge(q,c)
        fib=tuple(i for i in next(iter(dg)) if i>=5)
        horiz={tuple(j for j in i if j<5):v for i,v in dg.items()}
        if len(fib)<2: horiz=dual(horiz,5)
        cols.append((column(horiz,fib),q2*dot(c,c)))
    for i in (5,6):
        for a in horizontal:
            cols.append((column(wedge(q,a),(i,)),q2*dot(a,a)))
    assert len(cols)==1+20+8
    gram(cols)

# Homogeneous in the wavevector up to column rescalings. Fix z=1.
# Max degree of a Gram entry is 8. Use nine nodes per coordinate, 
# avoiding the coordinate singularity of the transverse basis.
for x,y in product(range(1,10),repeat=2): test(x,y,1)
test(0,0,1)
# At the pole, the six transverse directions are x,u,y,v,t,s.
# Use 2-bit characters (XOR is multiplication of the two glide signs).
chars=(1,1,2,2,3,3)
metric=sum(chars[i]==chars[j] for i in range(6) for j in range(i,6))
forms=sum(a^b^c==0 for a,b,c in combinations(chars,3))
assert (metric,forms)==(9,8)
print("Even z symbol passed. Pure z has 9 metric, 8 internal form,"
      " one external dual and one constrained warp.")
