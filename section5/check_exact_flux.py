"""Simultaneous period calculation. See Exact.md for the geometric proof."""
from fractions import Fraction as F
from itertools import product, combinations
import numpy as np


def holonomies():
    # Generators of the three paths in section 3. Intertwining their
    # generators checks the flat deformation for every angle.
    im = np.diag([1j, -1j, 0])
    jm = np.array([[0,1,0],[-1,0,0],[0,0,1]])
    k = np.diag([1j,-1j,1])
    for glide in (jm, jm @ k):
        assert np.array_equal(glide @ im, -im @ glide)
    clock = np.diag([0,1j,-1j])
    assert np.array_equal(clock.conj(), -clock)
    S = np.roll(np.eye(3, dtype=int), 1, axis=0)
    J = -np.eye(3, dtype=int)[:,[0,2,1]]
    R = S - S.T  # generator around the diagonal
    for glide in (J, S @ J, S.T @ J):
        assert np.array_equal(glide @ R, -R @ glide)
    # Rodrigues at 2pi/3, normalized generator R/sqrt(3).
    assert np.array_equal(2*np.eye(3) + R + R @ R, 2*S)


def nil():
    # (monodromy - identity)^(-T) times intersection form.
    a,b,c,d = -2,0,2,-2
    det = a*d-b*c
    assert det == 4 and all(i%2==0 for i in (a,b,c,d))
    link = [[F(c,det), F(d,det)], [F(-a,det), F(-b,det)]]
    def pairing(x,y):
        return sum(x[i]*link[i][j]*y[j] for i,j in product(range(2), repeat=2)) % 1
    basis = [(1,0),(0,1)]
    dual, = [x for x in product(range(2),repeat=2)
             if all(pairing(x,t)==F(1,2) for t in basis)]
    assert dual==(1,0)
    return pairing(dual,dual)


def sweep():
    h=F(1,2)
    u,v=(1,0,0,0),(0,1,0,0)
    half=(h,)*4
    pair=list(combinations(range(4),2))
    def wedge(x,y):
        return [x[i]*y[j]-x[j]*y[i] for i,j in pair]
    def mismatch(x,signs):
        return [(signs[i]*signs[j]-1)*val
                for (i,j),val in zip(pair,wedge(x,half))]
    assert mismatch(u,(-1,1,-1,-1))==[-1,0,0,0,0,0]
    assert mismatch(v,(1,-1,-1,-1))==[1,0,0,0,0,0]
    mixed=[h*wedge(x,half)[pair.index((idx,leg))]
           for leg in (2,3) for idx,x in enumerate((u,v))]
    assert mixed == [F(1,4)]*4
    # Compute (a,b,c) from the returning fibre coordinates. Check
    # the two affine maps on an affine basis of each lifted plane.
    def abc(u,v,s):
        return u-s, v-s, 2*s
    def returns(r,c):
        s = h*c
        return abc(-(r+s),s,h-s), abc(s,-(r+s),-s)
    for r,c in [(0,0),(1,0),(0,1)]:
        assert returns(r,c)==((-r-h,c-h,1-c),(c,-r,-c))
    def heights(c):
        # Use the same returned c on both graphs, b(c) and a(c).
        A,_=returns(0,1-c)
        _,B=returns(0,-c)
        assert A[2]==B[2]==c
        return A[1],B[0]
    A0,B0=heights(0)
    A1,B1=heights(1)
    # Opposite strip orientations (Exact.md §4) subtract the seam
    # changes and the integrals of the two affine heights.
    assert A1-A0==B1-B0==-1
    closure=h*((A0+A1)-(B0+B1))/2
    assert closure==F(1,4)
    return mixed+[closure,F(0)]


def parity():
    # Section 6. C acts by a signed permutation in this basis, of
    # determinant magnitude 1/2 in the original coordinates.
    C = np.diag([-1,-1,1,1])
    d = np.ones(4)/2
    basis = np.column_stack([d, C @ d, [1,0,0,0], [0,0,1,0]])
    assert abs(np.linalg.det(basis)) == 0.5
    assert np.array_equal(C @ basis, basis[:,[1,0,2,3]] * [1,1,-1,1])
    A, B = (-1,1,-1,-1), (1,-1,-1,-1)
    for j in (2,3):
        assert A[0]*A[j]==1 and B[0]*B[j]==-1  # P_B,uj = 0
    # Enumerate all residues of twice the minors, not a flux cutoff.
    residues=set()
    for u,v,t,s in product(range(2),repeat=4):
        if (u-t)%2==0 and (u-s)%2==0:
            residues.add((4*((v-t)%2),4*((v-s)%2)))
    assert residues == {(0,0),(4,4)}
    assert ((-16-4)%8,(20+4)%8) not in residues
    print("At fixed wall, links and p3prime, mixed pair changes modulo 8:",sorted(residues))


def test():
    # Exact.md §1: even under both glides, odd under z reflection.
    actions=[("xufw",0),("yvfw",0),("z",1)]
    allowed={frozenset(form) for form in combinations("xyuvfwz",4)
             if all(sum(leg in flips for leg in form)%2==parity
                    for flips,parity in actions)}
    triples=["xvw","yuw","xvf","yuf","xyf","uvw","uvf","xyw"]
    assert allowed=={frozenset(triple+"z") for triple in triples}
    # Section 2. No real 3-form class on the transverse torus survives
    # both glides. Test the invariant exterior basis in order x,y,u,v.
    transverse = [(-1,1,-1,1), (1,-1,1,-1)]
    for i,j,k in combinations(range(4),3):
        assert any(r[i]*r[j]*r[k]==-1 for r in transverse)
    # Twisted edges in units of d: B can be set to zero in closed words.
    def edge(word):
        val,sign=0,1
        for ch in word:
            val+=sign*dict(A=1,B=0,T=2)[ch]
            if ch!="T": sign=-sign
        assert sign==1
        return val%4
    assert edge("AB")==1 and edge("TBBAB")==3
    assert (edge("AB")+edge("TBBAB"))%4==0
    parity()
    holonomies()
    small,=[F(i,6) for i in range(-3,3)
            if (F(i,3)+F(1,3))%1==0 and (F(i,2)-F(1,2))%1==0]
    volume=F(1,16)
    step=F(1,2)/volume
    wall_factor=F(1,4)/volume/F(1,2)
    assert step==wall_factor==8
    wall=[wall_factor*x for x in [0]*4+[nil(),small]]
    changes=[x/volume for x in sweep()]
    target=[4,4,-4,-4,79968,F(20,3)]
    assert wall==[0,0,0,0,4,F(-4,3)]
    # Either orientation convention for each pairing gives the same residues.
    for signs in product([-1,1],repeat=5):
        assert all((t-r-s*k)%step==0
                   for t,r,s,k in zip(target,wall,signs+(1,),changes))
    origin=[(r+k)%step for r,k in zip(wall[:5],changes[:5])]+[wall[-1]]
    moves=[(t-r)/step for t,r in zip(target,origin)]
    assert moves==[0,0,-1,-1,9996,1]
    a,b,c,d,g,p=target
    assert p/2==F(10,3)
    assert a+p*c/8==b+p*d/8==F(2,3) and g-F(c*d,8)==79966
    print("[Calculated here] Wall Nil CS 1/2. Closing volume 1/4 modulo 1/2.")
    print("Wall shifts modulo 8:", *wall)
    print("Sweep shifts modulo 8:", *changes)
    print("Independent steps from", *origin, ":", *moves)
    print("Allowed together:", *target, ". See Exact.md for the chain construction.")


if __name__=="__main__":
    test()

