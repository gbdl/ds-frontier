# Localized fields and the static energy

Use eleven-dimensional Planck units. The external four-metric multiplier is denoted by u in the curvature derivation. The small constant called u in the programs is a separate change of units for the profiles.

## Homogeneous coordinates and reference family

The center lengths, reference lengths, three center shears and Wilson amplitude are given in winding.inputs(). The first seven entries of φ are log(length/reference length), in the order X,Y,U,V,F,W,Z. Their sum is σ. The next three are the orthonormal shears d_x,d_y,d_w. Call entry 11 β here to distinguish the wall Wilson scalar from the matrix of profile strains b. The fixed matrix R in scales371.txt is a fixed coordinate rescaling. Only its entries are input. All bounds on the localized energy follow from fresh checks in these coordinates.

Write q=(2π)³, k=2π/X and D=(2π)⁻¹ ∂ₓ. The coefficients in derivative units are

    a = 4F/(XYk),    ℓ = 8q/(UVFZk)
    r1 = 2q/(3XVWZk),  r2 = 2q/(3YUWZk),  r3 = q(79966+16β²)/(XYFZk)
    E₀ = [(r3−ℓ d_x d_y, 0, ℓ d_x), (0,0,r1−ℓ d_w d_x)]
    M₀ = [(−ℓ,0,−ℓ d_y), (ℓ d_w,0,r2+ℓ d_w d_y)]
    T₀ = [(a,0,0), (0,0,0)]
    W₀[V,u] = 2√(2q/(3Z))/(XUk),  W₀[H,y] = 8β√(2q/Z)/(XYk).

All other entries of W₀ vanish. The displayed E₀ is at the homogeneous minimizing value of the exact flux. To vary the exact-flux scalar, **add √(2/Q) e to the zero s,y entry of E₀**. The mean coordinate e measures this variation. In terms of the original exact flux amplitude,

    λ_ad − λ_* = (XYWZk/q) √(2/Q) e.

This triangular coordinate change gives precisely e²/2 in the homogeneous comparison. In the localized fit this component follows (1+f) like the other electric components. Its product with the twist in the Bianchi source vanishes because both have a common x leg. It changes no quantized period. The constant coordinate term dx∧dy∧ds∧dz is exact by dθ_t ∝ dx∧dy in the unfitted coframe. The oscillating x profile has zero mean. The extra horizontal contribution from the fitted s coframe has a coefficient proportional to (1+f) times the mean-zero primitive of f, also of mean zero. Use the purely magnetic branch. The 3-form adjustment and circle-connection adjustment are periodic primitives of the mean-zero fit times the electric and magnetic parts of the homogeneous mismatch. The bulk Poisson equation and wall fit are given in [Estimates.md](Estimates.md).

The energy used in the check is Q N/I² − exp(−σ) D_hom(φ)/D_ref, with Q = exp(−σ) k²/D_ref. D_hom is the positive magnitude of the homogeneous Casimir sum in [winding.py](../code/winding.py). Its lengths depend on d_w through the shifted short fibre length. The profile coefficients χ and p used for the Hessian multiply the gradient-normalized basis below by u₀ = √D_ref X_ref/(2π) ≈ 0.00136055. Thus the original gradient norm of all fluctuations is u₀ ‖(χ,p)‖. In the local action below p denotes the resulting warp function.

## Modes and coordinates

The next example spells out the polarizations when only x,y carry momentum. The full prescription follows the example. A star denotes the matched field at the current means. The flat Cartan angle is chosen at zero.

All spatial measures are normalized to unit volume in the unwarped reference frame at the given means. Bulk indices are x,y,u,v,z on the base and t,s on the fibre. Let D be the unwarped horizontal derivative divided by k. On a plane wave of indices (m,n) its symbol is i(m, nX/Y,0,0,0). D₀ uses the center lengths. Select the nonzero wavevectors inside the disk

    m² + n²(X₀/Y₀)² ≤ (λ X₀/Y₀)²,  λ = 0.12 Y₀/(2π).

The subscript 0 here means the rounded center, distinct from the reference lengths used to define log coordinates. Hold the disk and the following polarizations fixed in reference-frame components as the homogeneous fields change. All energy derivatives use the varying physical lengths. Set l parallel to (m,nX₀/Y₀), let r be the unit direction in the x,y plane perpendicular to l, and let J denote the three-dimensional space spanned by r,u,v.

| Variable | Independent polarizations per generic momentum orbit |
|---|---|
| η | 1 scalar |
| b | 6 trace-free symmetric strains on J plus z, with no mixed z index |
| d | 3 symmetric fibre strains |
| w | 6 fibre connection components on J |
| c | 10 two-form components on J plus t,s, giving a relative three-form with a last z leg |
| A | 10 one-form components on J plus t,s, for two wall Cartans V,H |
| p | 1 independent warp scalar |

For example, b is an embedded 5×5 symmetric matrix with b l=0 on each wave. Its z,z entry is minus the trace on J. These definitions pick a finite trial space. The separate wall test and the gauge and zero-mode qualifications are in [Sectors.md](Sectors.md).

Project the tensors and forms under the two glides. On x,y they act as (−x,y+1/2) and (x+1/2,−y). Index signs for x,u are (−,+), for y,v (+,−), for t,s (−,−), for z (+,+). V is even under both glides and H odd under both. Use the relative form with a z leg and the wall exchange parities below. When mn≠0 the four wavevectors in a sign orbit carry one real coefficient per polarization. The glides transport the polarizations, and their product relates opposite momenta, imposing the reality condition. On an axis one glide fixes the wavevector. Its half-translation phase has to match the tensor sign. There are 23 even and 13 odd physical polarizations on either axis. The warp is even. These counts have no role in the curvature bound.

For real fields the original gradient norm squared is

    ⟨|D₀η|² + 2|D₀b|² + 2|D₀d|² + |D₀w|² + |D₀c|² + |D₀A|² + |D₀p|²⟩.

Use Frobenius norms for strains and connections, independent ordered components for forms, and normalized wall measure and Euclidean Cartan trace for A. Choose any orthonormal mode basis for this norm and multiply by u₀ as above. Orthogonal changes of this basis leave the Hessian floor unchanged.


## Full sector with zero fibre momentum and even short labels

Let m,n,a,b,c be the covering indices on x,y,u,v,z. In the fibre-independent sector the reference covector divided by k₀=2π/X₀ is

    (m−a/2−d_x aX₀/U₀, (n+b/2)X₀/Y₀−d_y bX₀/V₀,
     aX₀/U₀, bX₀/V₀, cX₀/Z₀).

Retain the ball of radius Λ/k₀. The coefficients of the background and the Cartan action have half-periods on u,v. The bulk condition n_u+n_v+n_z+n_t+n_s even comes from translating all five of those coordinates by half a period. The active bulk block has no fibre momentum and even a,b. Endpoint identification then requires even c. A wall wave has no c index. Impose the glides and the normal reflection in this chart. The half-period shifts of x,y also preserve the neutral coefficient action and its glide restrictions. To find the stationary background one can keep m,n even. For the Hessian include all m,n. Odd m or odd n cannot mix with the β sector of even m,n.

Impose both glides, the normal reflection P and endpoint identification. On the cover the base tensors are now general transverse to l₀. The variable η is unchanged. The symmetric b has zero trace and b l₀=0. Each row of w is perpendicular to l₀. d is an arbitrary symmetric fibre strain. There are 1+9+8+3=21 metric components before the discrete projections. Replace the normal-constant relative potential c∧dz by a transverse three-form on the six directions perpendicular to l₀, including the fibres. Its variation of the flux is its exterior derivative divided by k, including the derivative of the fitted coframe. There are 20 internal form polarizations before projections. Keep p as an independent scalar. Take odd normal parity on mixed normal metric components and on tangential three-form components, and even parity on the other components. The odd external three-form gives the electric square described in [Bounds.md](Bounds.md) §7. The wall has no independent normal tower.

The internal base metric is K^(2/3) exp(2b), the fibre metric K^(−1/3) exp(2d) in coframe θ*+w, and the external multiplier K^(−1/3) exp(−tr d/2)(1+p), in this chart. The torus-bundle curvature reduction only requires fibre independence. Use all five base derivatives in it. Tangential fields of even parity have zero normal derivative at the walls. Odd normal metric components vanish there, and the extrinsic curvature on the smooth reflected family is zero. The tangential pullback of the relative potential vanishes. The wall transgression is unchanged. The horizontal Bianchi identity and its endpoint term thus give the same completed squares, also for the relative flux variation. At the wall b is block diagonal with normal strain b_zz. This explains why only a bulk field trace, and no new independent wall potential, enters the normal-band slope.

Use all five base derivatives in the torus reduction. The metric variables are η, the transverse traceless base strain, the symmetric fibre strain and the two transverse connection shifts. The internal form is a relative transverse three-form, with only its one-normal-leg part at c=0. Keep the independent warp p. The wall has two transverse one-forms A in the Cartans V,H, with five components apiece before glides. For a step of size t write f=dA/k in the fitted coframe, including the coframe derivative. The wall field is W*+tf. In addition to the relative form derivative, the bulk flux in k units gets

    Σ (t A∧W* + t² A∧f/2) ∧ dz
    + (1−4 z_coord) (kZ/8) Σ (2t W*∧f + t² f∧f).

Here dz denotes the unit normal leg and 0≤z_coord≤1/2. The sums are Cartan traces. The translated endpoint uses the same tangential fields for these even labels. This is the variation of the Chern–Simons transgression in [Fields.md](Fields.md). Make the same frame substitution and vary all weights and the Einstein divisor as there. The transverse square vanishes at the localized matched fields by Y*=−⋆₅dK*. The wrapped mismatch and the wall curvature remain in both the force and the Hessian. Charge, tension and the Bianchi endpoint term are included in this rewriting.

## Metric and four-form

Use K=K*+η, L=1+p, τ=tr d, and h=exp(2b). The base metric is K^(2/3) h, the fibre metric K^(−1/3) exp(2d) in coframe θ=θ*+w, and the external multiplier is K^(−1/3) exp(−τ/2) L up to constant normalization. The Einstein divisor is I² with I=⟨K L exp(τ/2)⟩. The background dual flux Y*=−⋆₅dK* follows the means. Varying η at fixed means leaves the original four-form fixed.

Use unit coframe legs for exterior forms and divide fluxes and curvatures by k. In the fitted coframe the reference four-form is Y*/k plus Σ θ*ᵢ∧Xᵢ, with

    Xᵢ = (dx ∧ Eᵢ + ⋆₃ Mᵢ) ∧ dz,      dθ*ᵢ/k = dx ∧ Tᵢ
    E=(1+f)E₀,  M=M₀,  T=T₀+f(T₀+M₀).

Here ⋆₃ uses y,u,v. In what follows W* denotes the actual two-forms dx∧(g_w W₀), one per Cartan. Let 𝒟 be the exterior derivative divided by k on tangential forms in the fitted coframe. It wedges D into the coefficient and differentiates each θ* using dx∧Tᵢ. This rule applies to both c and A. Put δW=𝒟A. For the one-normal-leg ansatz c∧dz, add the following four-form to the reference flux in k units.

    [𝒟c + Σ Aᵢ ∧ (W*ᵢ + δWᵢ/2)] ∧ dz
    + (1−4 z_coord) (kZ/8) Σ [2 W*ᵢ ∧ δWᵢ + δWᵢ ∧ δWᵢ].

For a general relative three-form replace (𝒟c)∧dz by its full exterior derivative divided by k. The sums here are over Cartans. The dimensionless interval coordinate z_coord runs from 0 to 1/2. With g_b=q/(16π²) and physical gauge perturbation α, the normalization is A=√(8g_b/Z) α. The wall transgression of the three-form is g_b tr(2α∧F*+α∧dα) modulo exact forms. Multiply this primitive by 1−4 z_coord and differentiate. Moving the normal leg last gives the first line. The second line gives precisely the endpoint change of tangential flux. It vanishes in the axial calculation. Gravitational Chern–Simons terms are excluded at the derivative order used here.

Now substitute θ*=θ−w in both the full four-form and the wall curvature W*+δW. Write the four-form in the new frame as Y + Σ θᵢ∧X'ᵢ + θ₁∧θ₂∧Z₂, where Y is now in k units. Write the wall field as horizontal W_B and mixed W_mix. There is no component with two fibre legs. The connection curvature is Cᵢ=dx∧Tᵢ+𝒟wᵢ. These rules include the quadratic dependence on the connection, gauge potentials and their products. 

## Static energy and second variation

Let E_j(b) denote the j-th exterior power of exp(−b) on horizontal forms. Stars without a metric argument use the oriented reference frame. Define

    V = exp(−b) DK + exp(b) ⋆₅Y
    U = ⋆₅[exp(−d) E₃(b) X'] + exp(d) E₂(b) C
    S_a(d) = sym[(D_a exp d) exp(−d)].

Fibre matrices act on the two rows. In the wall expressions b₄ is b restricted to x,y,u,v, B=bzz, and Π₋=(1−⋆₄)/2 on two-forms there. Form the following square arguments.

    L√2 exp(−b) S(d),                 L exp(−b) Dτ/√2,
    L V/K,                             L U/√K,
    L exp(−τ) E₂(b) Z₂,
    L exp(−B/2) (√2 Π₋ E₂(b₄) W_B/√K, exp(−d) E₁(b₄) W_mix).

In S(d), exp(−b) acts on the derivative index. In E_j(b₄) use the four-dimensional restriction. The last line is integrated on the wall. With S denoting all these groups, the numerator is

    N = ‖S‖²/4 − ⟨L² R_h/k²⟩/2
        − ⟨L exp(−b) Dp · (V/K + exp(−b) Dτ/2)⟩
        − 3⟨|exp(−b) Dp|²⟩/2.

Here R_h is the scalar curvature of the unit-determinant base metric. This form works for oblique momenta. It reduces to the axial action when the fields depend only on x and all longitudinal x components vanish.

For a displacement scaled by t, write S=S₀+tS₁+t²S₂+… . Its contribution to N'' is ‖S₁‖²/2 + ⟨S₀,S₂⟩. Include the explicit curvature and warp terms above. With subscripts denoting ordinary derivatives in the next formula,

    (N/I²)'' = N''/I² − 4N'I'/I³ − 2NI''/I³ + 6N(I')²/I⁴.

Mean derivatives also act on Q, the reference fields and the homogeneous Casimir term. The bound retains both terms of every squared variation. Uniform bounds on the higher powers of the profile displacement transfer the check from the matched fields to the shifted stationary point.

## Deriving the extra terms

The standard torus-bundle curvature decomposition for the base g=K^(2/3)h and fibre matrix h_f=K^(−1/3)exp(2d) contains R_g, minus one half the fibre-weighted curvature two-form norm, and

    −2 Δ_g ψ − |dψ|_g² − tr[(h_f⁻¹ dh_f/2)²]_g,  ψ=τ−log(K)/3.

The base conformal transformation gives K^(2/3) R_g=R_h−(8/3)Δ_h log K−(4/3)|d log K|²_h. Combine with the external warp gradient −3|d log u|²_h, where u is the external multiplier, and integrate the Laplacians by parts with weight L²/2. Include the gravitational boundary term. Normal metric derivatives vanish on the trial family at the walls. Substitution of the signed tension using the transverse Bianchi identity completes V and U. The cross term from the derivative of L is the explicit mixed warp term in N.

In this integration the wall pullback of Y can be nonzero. With the orientation above, the signed endpoint difference of the horizontal flux gives the additional wall term −⟨L² tr(W_B ∧ W_B)/K⟩/4, interpreting a four-form by its reference volume component. Indeed each endpoint contributes with opposite tangential G and the normalized interval length is Z/2. The factor from integrating the Bianchi term is 1/(2k²) in physical flux units. Together the endpoints give −2g_b/(Zk²) times tr(F_B∧F_B). Since det exp(−b₄)=exp B, this combines with the ordinary wall norm to give the stated √2 Π₋ square. Reversing the orientation interchanges the two projectors and leaves the bound unchanged.

Finally put H_ijk=(D_i h_jk) with all three indices converted to the h-orthonormal frame by exp(−b). The base contribution is exactly

    ⟨L² (Σ H_ijk²/8 − Σ H_ijk H_jik/4) − L D_i p D_j h^ij⟩.

The last contraction uses unconverted reference indices and h^ij is the inverse matrix. To check it, use Γ^j_ij=0 and h^jk Γ^i_jk=−∂_j h^ij in the Ricci contraction. Integrate the double divergence by parts once. At quadratic order this gives ⟨|Db|²/2 − |div_D b|² + 2 Dp·div_D b⟩. The divergence vanishes at the reference geometry by the polarization choice. The estimates include its small change with the means and the entire higher-order curvature expression.
