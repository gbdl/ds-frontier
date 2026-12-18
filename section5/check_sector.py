"""Algebra and lattice checks accompanying Sector.md."""
from fractions import Fraction as F
from math import gcd
import numpy as np

def check(a,b):
    np.testing.assert_allclose(a,b,rtol=0,atol=1e-12)

def test():
    I=np.eye(3)
    z=np.exp(2j*np.pi/3)
    D=np.diag([1,z,z*z])
    S=np.roll(I,1,axis=0)
    J=-I[:,[0,2,1]]
    check(D @ S,z*S @ D)
    check(J @ D.conj() @ J,D)
    check(J @ S @ J,S.T)
    E=np.array([I]*3,dtype=complex)
    U=E @ D; V=E @ S
    tau=lambda W: W.conj()[[0,2,1]]
    inv=lambda W: np.linalg.inv(W)
    # W_sigma_flat = g_s^(-1) at a=1. Its first entry is W_sigma^(1).
    W_sigma_flat=E.copy();W_sigma_flat[0]*=z
    b=np.array([J,S @ J,S.T @ J])
    check(W_sigma_flat @ tau(W_sigma_flat),E)
    check(b @ tau(b),np.array([I,S @ S,S.T @ S.T]))
    ab=W_sigma_flat @ tau(b);check(ab @ ab,inv(W_sigma_flat))
    check(W_sigma_flat @ tau(U) @ inv(W_sigma_flat),inv(U))
    check(W_sigma_flat @ tau(V) @ inv(W_sigma_flat),V)
    check(b @ tau(V) @ inv(b),inv(V))
    check(b @ tau(U) @ inv(b) @ inv(U), np.array([I,I/z,I*z]))
    # Diagonal entries of the magnetic generator.
    V_m=np.array([1,1,-2])/3
    A=np.array([[0,1,0],[-1,0,0],[0,0,1]])
    ku=np.diag([1j,-1j,1]);c=ku @ ku
    def B(u): return np.diag(np.exp(1j*np.pi*u*V_m)) @ A @ ku
    for u in [0,.25,.647,1]:
        check(B(u+1) @ ku, ku @ B(u)/z)
        check(B(u) @ B(u), np.diag(np.exp(2j*np.pi*u*V_m)) @ c)
        check(A @ B(-u) @ A @ B(u),c)
    check(A @ A,c)
    check(A @ ku @ inv(A),inv(ku))
    check(np.linalg.matrix_power(inv(ku) @ np.diag(np.exp(.5j*np.pi*V_m)),3),
          np.diag([-1,1,-1]))
    print("[Calculated here] Clock, shift, glide squares and inverse central phases")
    # Abelianization with local coefficients, using A, B and T and
    # lowercase for the inverse letter.
    def chain(word,s):
        c=np.zeros(3,dtype=int);pre=1
        for l in word:
            k="ABT".index(l.upper())
            c[k]+=pre*(1 if l.isupper() else -s[k])
            pre*=s[k]
        assert pre==1
        return c
    rel=["ABABt","ABBaBBTT","BAAbAAtt","ATaT","BTbT"]
    twisted=[-1,-1,1]
    rows=[chain(x,twisted) for x in rel]
    check(rows,[[2,-2,-1],[0,0,2],[0,0,-2],[0,0,0],[0,0,0]])
    check([chain(x,[1,1,1]) for x in rel],
          [[2,2,-1],[0,4,2],[4,0,-2],[0,0,2],[0,0,2]])
    # In the cycle basis d=A-B, T, the first row eliminates T=2d.
    t_in_d=rows[0][0]
    def in_d(row):
        a,b,t=row
        assert a==-b
        return a+t*t_in_d
    order=gcd(*(in_d(row) for row in rows[1:]))
    after=gcd(order,t_in_d)  # impose T=0
    assert (order,after)==(4,2)
    cones=[in_d(chain(word,twisted))%order for word in ("AB","TBBAB")]
    assert cones==[1,3] and sum(cones)%order==0
    assert F(-32,4)==-8 and F(-32,16)==4*F(-1,2)
    trace=F(1+1+4,9)
    dot=1*1+0*(-1)+(-1)*0
    h_small_candidates=[F(j,6) for j in range(6)
           if (F(j,3)-trace)%1==0 and (F(j,2)-F(dot,2))%1==0]
    assert h_small_candidates==[F(5,6)]
    for k in range(-8,9):
        p=F(20,3)+4*k
        assert ((-8+p)/4-trace)%1==0
        assert (((-8+p)/8-h_small_candidates[0])%1==0)==(k%2==0)
    assert F(1,2)/F(1,16)==8
    assert F(gcd(24,20),3)==F(4,3)
    assert {5*k%6 for k in range(-2,4)}==set(range(6)) and 4+3*8==28
    for a,b in [(1,-1),(-4,5)]:
        assert 4*(a+F(5,6)*b)==F(2,3)
    assert 79968+F((-4)**2,-8)==79966
    print(f"[Calculated here] Twisted orders {order} then {after}. "
          f"Cone classes {cones[0]} and {cones[1]} cancel modulo {order}.")
    print("Charge -32 on the cover. Periods -1/3, -1/6. Qs step 4. n1 step 4/3.")
    print("See Sector.md for the integral extension and the scope of these checks.")

if __name__=="__main__":
    test()

