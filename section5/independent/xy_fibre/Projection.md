# The two lowest magnetic wavefunctions

At zero momentum along y,v,t,s, the two states and the spin-lowering wall one-form transform as follows. A and B include the gauge identifications.

| | State 0 | State 1 | One-form polarization |
|---|---|---|---|
| A | State 0 | State 1 | −1 |
| B | State 1 | State 0 | +1 |

So A acts by minus the identity on the two **vector** states. No combination survives. Here is a derivation including the gauge sign, the effect of shear and the fitted magnetic field. Run `python3 projection.py` to check the matrix and Fourier-label algebra using only integers.

## Bundle data and the sign

Use the bundle transitions of Appendix A.1 and the geometric maps in `eq:generalmaps`. The table below includes the nontrivial magnetic v transition. Specifying only the field strength and the inversion of two coordinates would leave the equivariant sign undetermined.

Let M=diag(1,1,−2)/3, H=diag(1,−1,0), D_m=exp(iπH/2), c₂=D_m², J_m=(iσ₂)⊕1. On e_j with indices modulo three set D e_j=ζ^j e_j, S e_j=e_{j+1}, J e_j=−e_{−j}, ζ=exp(2πi/3), h=(ζ⁻¹,1,1). The matrices for the glides and four translations are

| Map | Magnetic SU(3) | E₆ |
|---|---|---|
| A | J_m | h⁻¹τ |
| B | exp(πiMu) J_m D_m | (J,SJ,S⁻¹J)τ |
| u+1 | D_m | (D,D,D) |
| v+1 | c₂ | (S,S,S) |
| t+1 | c₂ | 1 |
| s+1 | 1 | h |

Here τ is the E₆ involution that conjugates all three SU(3) group elements and exchanges factors 2 and 3. The 27 consists of three nine-dimensional matrix spaces with index pairs 23, 31 and 12. A matrix in space ij transforms as P ↦ g_i P g_j⁻¹. The charge −2/3 sector is magnetic row 3 of (3,27). On this row J_m, D_m and c₂ are +1. Zero s momentum selects space 23, where h acts trivially. Zero v momentum selects matrices commuting with S. They are spanned by the three powers S^j. The conjugate sector has the conjugate wavefunctions and identical parity.

On 23, τ acts by **plus transpose**. Transpose intertwines the two group actions because (g₂ P g₃⁻¹)ᵀ = ḡ₃ Pᵀ ḡ₂⁻¹. By irreducibility and τ²=1 the only ambiguity is a sign. Transpose has determinant −1 on nine matrices (three antisymmetric directions). Exchanging the other two spaces by mutually inverse maps contributes (−1)⁹=−1. Every E₆ element has determinant +1 in the 27 since the group is connected and semisimple. Thus the sign must be plus. The map on the complex matrix space is linear.

## Direct calculation without unfolding

Use period-one x and u and define a bundle action by transporting the value at p to gp with the given matrix. With the spectator momenta zero the relevant maps are

    A    (x,u) → (−x,−u)       P → Pᵀ
    B    (x,u) → (x+½,u)       P → exp(−2πiu/3) (SJ) Pᵀ (S⁻¹J)⁻¹.

The colour of a Fourier mode of frequency m/3 along u is S^m, since D S^m D⁻¹=ζ^m S^m. For the homogeneous field at zero shear the two independent solutions annihilated by the magnetic lowering operator are

    Ψ_r(x,u) = Σ_{m ≡ r mod 2} S^m exp(2πimu/3) f(x+m/2),    r=0,1
    f(q) = exp[−(2πX/3U) q²].

Indeed each m has a single solution up to a multiplier, by the first-order equation below. The unit x translation B² shifts m to m−2, with no additional constant phase, so the multipliers must be periodic modulo two. This explains why there are two states despite the three colour matrices. Equivalently one can unfold to a single 3X by U torus with two flux quanta.

* A takes m to −m. The colour transposes to S^(−m), the Fourier phase matches at −u and the envelope is even. Both residue classes are fixed. There is no relative phase.
* B takes m to m−1. Its phase shifts the u frequency by −1/3. The colour changes to S^(m+2)=S^(m−1) since J S J⁻¹=S⁻¹. The envelope at x+½ with label m−1 has the same argument as at x with label m. Thus B interchanges the states.

In the coframe eˣ=X dx, eᵘ=U(du+a dx), the potentially destabilizing circular one-form is proportional to eˣ−i eᵘ for this charge. A reverses both legs, B preserves both. The projection onto invariant vector states therefore contains (1−I₂)/2. It vanishes on the whole doublet, before imposing transverse gauge.

## Why the fitted comparison has the same parity

Take the fitted magnetic potential in the gauge 2π M b(x) du, b′=g_w(x), b(0)=0. Here b(x) denotes a primitive, unrelated to the homogeneous H Wilson amplitude. The fit has even curvature, half-periodicity and mean one by the symmetric source arrangement and the normalized wall slice average. Thus b is odd and b(x+½)=b(x)+½. In these coordinates a is the constant u-shear in the metric. At zero companion momenta write

    ∇u = ∂u + (4πi/3) b(x)
    D_X = (∂x−a∇u)/X,     D_U = ∇u/U,     R = D_X−iD_U.

For each Fourier term, RΨ=0 gives f′(q)=−(4π/3)(X/U−ia)b(q) f(q), since b(x)+m/2=b(x+m/2). Therefore

    f(q) = exp[−(4π/3)(X/U−ia) ∫₀^q b(w) dw].

This even envelope proves the same actions directly, including the shear phase. The nonuniform field can split or mix eigenfunctions of the orbital Laplacian. The two functions here span the kernel of R, which is all the lower bound requires. At the displaced solution the wall estimate uses this fitted comparison operator and bounds the subsequent changes of the connection, metric and bulk flux separately.

## Which modes could evade this projection?

A also shifts y by ½. Since A² acts trivially on this colour, the y label is an integer. An odd y harmonic can compensate the polarization sign. Its positive squared momentum is at least (2π/Y)², over 42 times B_L=4π/(3XU) throughout the tested region. This dominates the adverse spin cost, at most 2×1.021 B_L in the fitted comparison. Nonzero v,t,s labels are handled by the larger gaps in [Sectors.md](Sectors.md).

At zero companion momentum, the allowed spin-lowering coefficient is orthogonal to ker R. In physical units [D_X,D_U]=iB(x), B(x)=B_L g_w(x)>0. The orbital operator is R†R+B(x), and RR†=R†R+2B(x)≥2 min B. The nonzero singular spectra agree, giving at least 3 min B for the orbital cost of this polarization. This proves the spectral inequality used in [wall.py](wall.py). It requires no use of the stronger transverse-gauge estimate of 7 min B.
