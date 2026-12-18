# Derivation and checks of the uniform bound

Throughout, a coefficient means the coefficient of t² in the energy on a displacement of size t. Double it for the Hessian. Use the potential and units of [Fields.md](Fields.md). This file strips off the common positive factor Q/I² at the stationary point, while including the derivatives of I. Use k=2π/X at the current means as the derivative unit. Spatial integrals are averages in the unwarped coordinate measure, with the two wall images averaged. All exterior norms count one ordered component per index set. Matrix norms are Frobenius unless specified. The external block may be taken flat Euclidean for the static curvature calculation. Its four identical metric factors represent the four-dimensional warp. The four-dimensional Einstein term itself is accounted for by I.

The driven family has zero fibre momentum and even short labels. We call the other neutral sectors the complementary sectors. The symbols M and j in this note are a peak bound and a flux-lift bound, independent of the two-by-two M and the force j in the main text.

## 1. Define the field space before differentiating

Keep the chart of [Fields.md](Fields.md) in the entire fibre-zero family with even u,v,z labels. For the complementary sectors first use the homogeneous center coframe and its dual frame derivatives D₀, divided by k. Use the eigenvalues of the positive **component** Laplacian in that coframe to set the cutoff in physical momentum. This spectral prescription concerns the unwarped reference fields. The fields and the constraints are varied in a finite space. The background includes the entire matched profile. The estimates are unchanged if some retained transverse directions are removed from the complementary sectors.

**Metric and warp.** In the displaced orthonormal frame vary the internal metric by exp(t h_int) and the external multiplier by exp[t(−tr h_int/4 + p)]. The coefficient functions of h_int obey the reference transverse conditions Σᵢ D₀ᵢ hᵢⱼ=0. Let h consist of h_int and four diagonal entries −tr h_int/4. Then tr₁₁ h=0. A pure p variation changes only the external metric. These coordinates extend the chart of the driven family smoothly by taking its moving coframe as the initial frame. They are used for second derivatives as well as first derivatives. The choice of nonlinear chart matters for a finite variational problem if the full, unprojected equations have a residual.

**Forms.** In the reference coframe vary the independent relative internal three-form by t c. Its pullback to each endpoint vanishes. Write f=dc/k, including the derivative of the coframe. Vary the two Cartan potentials by t a in the center coframe, in the same physical normalization as A in [Fields.md](Fields.md), on the slice Σᵢ D₀ᵢ aᵢ=0. Put F₁=da/k. Use the transgression of the *displaced* wall connection to specify the induced part of the bulk four-form. This gives a triangular chart for the form and wall variables, detailed in §5 below. Quotient by closed directions in c. In a complementary sector, a nonzero Fourier label on t,s,u or v gives a homotopy inverse for d on closed forms by contraction with that coordinate vector divided by its Lie derivative. It preserves the relative boundary condition. Thus there is no independent flat internal three-form in these sectors.

At nonzero z level both normal parities occur, including odd mixed metric components and odd tangential three-form components. The reflection boundary conditions and the linear glide and exchange projections are imposed on all fields. We obtain the inequalities on the cover and then restrict. No assumption of the zero-normal-momentum count of 36 is made for a general complementary sector. The one physical wall has six tangential frame indices. Its translation to the other endpoint can have either sign. There is no independent tower in z for a wall field.

**Edge of the cutoff.** At fixed nonzero t label the horizontal derivatives D₀ₓ ± iD₀ᵧ are oscillator ladder operators. In using the transverse slice one can group horizontal circular tensor indices with oscillator level. Contracting an index by a circular derivative changes level by one, compensated by removing the opposite circular index. Equivalently assign weights ±1 to circular slots, with signs chosen so that divergence preserves level plus total slot weight. The other derivatives have weight zero. The constant twist has one x and one y in the antisymmetric area form, hence zero weight. Take whole such groups meeting the cutoff, including the corresponding scalar and gauge-parameter slots. The span of levels in a group of tensors of rank at most four is at most eight steps. The estimates allow twelve, including a derivative. Both signs of the t label are included with conjugate conventions. This avoids forcing individual tensor components to vanish on only one side of a ladder step. One can instead use the transverse subspace with a sharp component cutoff. For zero t label use ordinary Fourier transversality.

The choice is a reference gauge slice. A useful check of its nondegeneracy for the complementary metric sector uses the symmetric reference gradient of a one-form ξ. With unit component gradient, integration by parts gives its squared norm at least (1−0.2/3200)/2, allowing for the commutator in §5. In the displaced orthonormal frame the symmetric gradient changes by less than 0.06+Ω/0.95 in norm, using the inverse-frame difference and the connection bound in §3. This is smaller than the reference lower singular value. Pairing with the reference symmetric gradient thus still gives an invertible projected gauge condition. The normal component of ξ is odd. Infinitesimal diffeomorphisms also act on flux, sources and warp, so the metric gauge is fixed first. The static chart specifies a regulated density fixed in these coordinates. This finite calculation should not be identified with diagonalizing the full constrained equations on the localized geometry.

**Why the complementary sectors have zero slope.** In the proposed leading action, all coefficients at a configuration in the driven family are independent of t,s in the invariant frame. They are invariant under the half-period translations of u and v. This includes the translated regulators, flux and Cartan field strengths. For the wall use the transgression, which only needs these field strengths. The stationary displacements can depend on all five base directions with even labels. A complementary neutral sector has a nonzero signed pair (n_t,n_s) or a nontrivial u or v half-translation character. The bulk condition n_u+n_v+n_z+n_t+n_s even fixes the parity of n_z from the other labels. The wall has no z label. This proves zero slope, including in the complementary warp variations, and zero mixed second derivative with the driven family. Use orthogonality on the cover even though the glides can exchange opposite labels. At quadratic order in real fields one sums the Hermitian pairings of signed labels. The different u,v **parities** decouple, allowing arbitrary mixing within each. Couplings to the other wall generators vanish by the invariant trace on the Cartan background. This uses classical locality and the specified homogeneous Casimir approximation.

## 2. Two inequalities on waves

Write r=1/3200. For any component w in the complement in one signed fibre and u,v-parity block we use

    ‖w‖₂ ≤ r ‖D₀w‖₂,       ‖w‖∞ ≤ M ‖D₀w‖₂,       ‖w‖∞ ≤ T ‖w‖₂.

Use M<0.64948 and T<12575, including arbitrary superpositions within each block. Sum quadratic estimates across blocks. In bound_u.peaks take L²=0.12²+12×2×4×2π×37/(X₀Y₀) to allow for the oscillator steps. This upper bound uses |n_t|≤37, which covers the cutoff. For each admitted nonnegative triple a,b,c up to 5 take its number n of sign choices and
     
    m² = (2π)² [(a/U)²+(b/V)²+(c/Z)²] + δ ,
    
where δ=0.01230² if both a and b are even, and zero otherwise. When both are even the remaining neutral sectors have nonzero fibre momentum. Omit triples with m²>L². A wall has c=0.

For each short and signed fibre label the x,y problem is a unitary line bundle over a rectangle. The shifts from the u,v shears are constant gauge potentials there. In unit-volume normalization its heat-kernel diagonal is bounded by

    H(v)=exp(−m²v)(1+X₀/√(4πv))(1+Y₀/√(4πv)).

For example, periodize the planar magnetic heat kernel. The absolute value has prefactor B/(4π sinh Bv) and Gaussian exponent −B coth(Bv) times squared distance divided by four, with B the constant horizontal magnetic frequency. Both are bounded by their free Gaussian values. All image phases have modulus one. Poisson summation gives the free rectangular Fourier sum, bounded by one plus the Gaussian integral in each coordinate. This reasoning also applies at B=0. Cauchy–Schwarz in the eigenfunction expansion bounds the squared peak per unit gradient by the diagonal sum of k²/λ over λ≤L². Since 1/λ≤exp(0.4)∫_{0.4/L²}^∞ exp(−vλ)dv on those eigenvalues,


    inverse-sum bound per signed triple = k² exp(0.4) ∫_{0.4/L²}^∞ H(v) dv
    counting bound per signed triple = exp(1)(1+X₀d)(1+Y₀d),  d=√((L²−m²)/(4π)).

The latter uses heat time 1/(L²−m²). For M² use the smaller of the inverse-sum bound and k² times the counting bound divided by m². For T² use the counting bound on the wall, including differentiated modes. Multiply by n, sum inside each parity block, then take the largest block bound. For a bulk wave restricted to a wall use 3r per reference gradient. There are at most six normal labels of the same parity at fixed tangential momentum, and √6<3 by Cauchy–Schwarz.

## 3. Bounds on the actual displaced geometry

Use μ=K^(2/3) L_w² for the eleven-volume weight, where L_w=1+p_driven and p_driven is the warp displacement in the driven family. The external metric multiplier before varying the complementary fields is U_w=K^(−1/3) exp(−τ/2)L_w. The wall volume weight is K^(1/3)L_w² exp(−b_zz). The plane volume weight is L_w²/K. These follow by determinants of the coframes in [Fields.md](Fields.md). Write E for the displaced frame derivative divided by k and ω for the corresponding spin connection in the same units.

Here are details for checking setup(). All caps on the displacement in the driven family and its mean values are tested in [check.py](../code/check.py). The original gradient displacement is below s=1.03×10⁻⁷. The peak amplitude is at most 2s and each peak gradient at most d=4860 Dmax s<0.003, by the covering Fourier sum. The same bound d works for a differentiated relative form or a curl without its algebraic twist, by the exterior symbol at each Fourier wave. Log lengths change by less than ε=0.00004 and the three shears by less than 3×10⁻⁷. In a coframe with the fixed fractional shear absorbed, each off-diagonal change from a mean shear is at most exp(ε)(3×10⁻⁷+0.001×2ε). The fitted fibre connection correction costs at most fit×P/2 by integrating the Fourier series on even x harmonics, since the change in its twist is f(T₀+M₀). Here fit and P denote scalar bounds from [source.py](../code/source.py). The additional coframe strains and shifts cost at most 20s including products. Factoring the powers of K on the left of the coframe, the matrix and its inverse differ from identity by at most exp(0.00010)−1, by multiplying these near-identity factors. The numerical inequalities reserve exp(0.001) for the products, including the external and wall determinants.

In particular √μ E has principal diagonal (1 on the five base indices, √K on the two fibre indices) with the small frame errors just bounded. Its singular values lie in [l,H]=[0.94,1.02]. Its Frobenius distance from the center derivative matrix is at most v₀=0.09. Thus the raw displaced divergence of h has weighted norm at most v₀ per unit reference gradient. In the weighted squared norm of a four-form the K powers are K^(j−2) for j fibre legs. For a wall two-form they are K^(j−1). The resulting squared weights on center forms are in [0.92,1.30] and [0.95,1.05] respectively. Use 0.889<K<1.031 everywhere and 0.98<K<1.02 on the wall.

The connection bound per unit reference gradient of w is

    ‖√μ |ω| |w|‖₂ ≤ Ω = 1.4 × 0.033 M + 0.8 r .

In the connection estimate separate the scale factors K raised to powers p_i on the eleven orthonormal legs. Holding the other frame factors fixed, Cartan's torsion-free equation gives the following contribution to the connection one-form for i≠j,

    ω_ij = p_i (E_j log K) e^i − p_j (E_i log K) e^j.

Summing squares in the frame gives at most 2 Σ p_i² times the squared gradient of log K. Here Σ p_i²=5/9+6/36. Including the upper weighted frame factor, inverse K and small frame conversion gives a coefficient below 1.4. For the smooth part use the Koszul bound below with cap 0.8. Use the actual stationary derivative peak to check this cap and the enlarged smooth and wall field bounds. Hence Ω=1.4×0.033 M+0.8/3200 suffices. The displaced metric gauge condition still obeys the nondegeneracy check in [Bounds.md](Bounds.md) §1.

For the other derivatives use the twist below 0.1 and the strain, shift and external log gradients. For a strain derivative use ‖(D exp b) exp(−b)‖≤exp(2‖b‖)‖Db‖, likewise for d_fibre, and |Dτ|≤√2‖D d_fibre‖. The external legs each cost at most |Dτ|/4+|D L_w|/(2L_w). Summing these, the derivative of the connection shift and the residual frame factors costs at most 20d beyond the twist. Multiplying by 2 covers the K scaling and conversions of up to three legs. Thus (3/2)√2×2(0.1+20d)<0.8. This separates the large localized gradient from terms that can use the small rms bound r.

The four-form G/k in center units has a rough part of rms below 0.033 and a smooth part of peak below 0.12. Use the transverse fitted Y*=−⋆dK* for the rough part. Bound the wrapped flux and all displacements in peak norm from the coframe and the wall lift of [Fields.md](Fields.md). The wall field strength in the same wall units has peak below 0.005. The estimates for these changes appear in change and curl in setup(). Consequently the weighted multiplier norms of the background four-form and wall two-form on a unit-gradient bulk displacement are at most

    g = √1.30 (0.033 M + 0.12 r),      w = √1.05 × 0.005 × 3r .

## 4. Metric and tension

For these estimates use the original curvature, flux, tension and wall terms before completing any squares. In particular the bare flux term is +¼‖G/k‖² with the eleven-volume and inverse-metric weights, and the bare wall term is +¼‖W‖² with the wall weights. There is **no second copy** of the endpoint term from completing the squares. Through the wall lift, the bare calculation includes precisely the changes in four-form required by the boundary condition. The Poisson profile and the solution in the driven family still use the complete-square construction.

In exponential metric coordinates, tr h=0, the Einstein term −½∫R₁₁ μ contributes

    ⅛ ∫ (|∇h|² − 2|div h|² − 2 R_acbd h_ab h_cd) μ .

Curvature is in k² units. To check the formula, the first derivative is ½∫tr(Ric h) μ in mixed indices. The second derivative of the mixed Ricci tensor includes −h Ric from differentiating the inverse. Insert δΓᵃ_bc=(∇_b hᵃ_c+∇_c hᵃ_b−∇ᵃ h_bc)/2, with δΓᵃ_ab=0. Integrate by parts and commute the two derivatives in the crossed contraction. The resulting Ricci term cancels the inverse variation, leaving the displayed Riemann term. No Einstein-background equation was assumed. Work on the reflected double, or include the gravitational boundary term on the interval. The smooth parity family has zero extrinsic curvature there. The induced tangential four-form boundary values can be nonzero. They enter algebraically in the flux energy. The regulated density may also be approached by smooth symmetric densities with the same bounds.

Per unit ‖D₀h‖₂, the weighted covariant gradient has lower bound l−2Ω. The divergence is at most v=v₀+(√11+1)Ω by contraction of the two frame connection terms. For the integrated Riemann contraction use

    R_acbd = E_b ω_acd − E_d ω_acb − [E_b,E_d]ʲ ω_acj
             + Σⱼ(ω_ajb ω_jcd − ω_ajd ω_jcb).

Integrate each derivative term by parts against h_ab h_cd. The derivative on the contracted index costs v₀, the derivative on the other tensor costs H, and the frame divergence costs √11 Ω. The commutator structure coefficients have norm at most 2|ω| by zero torsion. The last two products cost at most |ω|²|h|² each by matrix Cauchy–Schwarz. Thus the absolute integrated contraction is at most

    R_h = 2Ω(v₀+H+√11 Ω)+4Ω².

This step avoids using the peak tidal curvature at the source.

For the negative tension use the positive normalized source density ρ. Its absolute prefactor is 32q/(2XYUVZk²) times the plane weight L_w²/K. The parallel six-plane volume under an exponential strain has quadratic coefficient (tr h_parallel)²/8+‖h_parallel,perpendicular‖²/4 relative to its initial volume, by expanding the restricted determinant. The trace pairing costs at most (30/11)|h|² since tr h=0. We round the combined coefficient up to |h|². Pair with ρ using the block peak M. This costs at most (0.0093/2) 1.14 M² per unit squared gradient.

At p=0, the weight in the Einstein divisor I is multiplied by exp(t tr h_int/4). The first derivative vanishes by the selection rule. Thus the correction to the stripped coefficient is −N I''/I. Use 0<N<10⁻⁵ from the energy and profile majorant for the driven family, I>0.999 and I''/I≤2r² per unit squared gradient by the trace inequality and K L_w exp(τ/2)<1.04. The classical N alone enters since the leading Casimir function is already in Einstein frame and depends only on the means.

For x=‖D₀h‖₂/√8 the total lower diagonal so far is

    (l−2Ω)² − 2v² − 2R_h − 8(0.0093/2)1.14 M² − 8×10⁻⁵×2r².

## 5. Flux, wall and their mixing

Put y=‖f‖₂/2 and z=‖D₀a‖₂/2. The letters x,y,z here are sizes. They have no spatial index. For the exterior derivative of a, contract the crossed terms in the antisymmetric gradient by parts. The reference divergence is zero and the only commutator is the x,y twist times a fibre derivative, with coefficient less than 0.1. The resulting squared norm differs from the squared component gradient by at most 0.2r times that gradient squared. Differentiating the coframe itself costs at most another 0.1r in norm. Thus

    a₀‖D₀a‖₂ ≤ ‖F₁‖₂ ≤ a₁‖D₀a‖₂,     a₀=0.999,  a₁=1.001.

Expand the total bulk flux as G/k + t(f+j₁) + t²j₂. Modulo a relative exact change, the transgression primitive on the wall is proportional to tr(2t a∧W + t²a∧F₁), where W is the displaced background. Extend affinely in the normal coordinate between the two signed endpoint primitives. The normal change has coefficients given by the endpoint averages of tr(a∧W) and tr(a∧F₁)/2, with the normal leg last. The tangential change has the signed endpoint interpolation of tr(2W∧F₁) and tr(F₁∧F₁) times b=kZ/8. These factors follow by differentiating the primitive as in [Fields.md](Fields.md). The two endpoints can be translates of one another. Averages and interpolation cost at most one by convexity in either measure. Changes of the normalized normal leg cost at most 1.001. The wedge of a one-form with a form costs at most the product of norms. For two two-forms use √6<3. Thus

    ‖j₁‖₂ ≤ j ‖D₀a‖₂,      j=1.001×0.005 (r+6b a₁)
    ‖j₂‖₁ ≤ c(r,1) ‖D₀a‖₂²,  ‖j₂‖₂ ≤ c(M,T) ‖D₀a‖₂²
    c(P,D) = 1.001(P a₁/2+3b D a₁²).

The last bounds are per paired block when used against an invariant background. For complex Fourier components take conjugate pairings and sum the squared norms. The norm of a differentiated wall form in the peak estimate costs T times its rms. The large transverse background is paired in L² and the smooth background in L¹. Hence the adverse quadratic transgression contributes at most

    CS = 2×1.30 [0.033 c(M,T) + 0.12 c(r,1)]

to the z² coefficient. This bound allows either sign of the wall-induced stress.

For the metric coupling, write A₄ for the sum of h acting on four form indices. At zero independent p the flux weight in the initial orthonormal frame varies by exp(−t A₄). The coefficient, with initial weights understood, is

    ¼ (‖f+j₁‖² + 2⟨G/k,j₂⟩ − 2⟨A₄ G/k,f+j₁⟩ + ½‖A₄ G/k‖²).

Use ‖A₄‖op≤2|h| by diagonalization. For the wall two-form replace A₄ by A₂+h_zz/2 because removal of the normal volume contributes exp(−t h_zz/2). At the wall mixed normal strains vanish. The operator bound is again 2|h|. The Cartan curvature varies linearly. Drop both nonnegative squared metric terms. With the background multiplier bounds from §3, the other diagonal entries and the absolute off-diagonal entries of the comparison are

    B_yy = 0.92,            B_zz = 0.95 a₀² − CS
    |B_xy| ≤ √2 × 2g √1.30
    |B_xz| ≤ |B_xy|_bound j + √2 × 2w √1.05 a₁
    |B_yz| ≤ 1.30 j .

Each off-diagonal enters twice. The small size of the linear lift leaves the bulk form free to vary independently. Replacing that form by its minimizing value without checking its own sign would lose this information.

For the remaining wall generators see [Sectors.md](Sectors.md).

## 6. Independent warp constraint

Vary the external multiplier by exp(tp) at fixed internal fields. The eleven-scalar curvature of the warped product is R₇−4Δ₇ log U_w−5|d log U_w|², with derivatives in k units. Expanding the volume factor exp(2tp) and integrating by parts gives the Einstein coefficient

    ∫ μ [−p² R₁₁ + 2p E log U_w · Ep − (3/2)|Ep|²].

For ‖D₀p‖₂=1 the mixed term costs at most 4ΩH by the external spin connection. For the integrated scalar curvature use the frame formula in §4 and contract the two index pairs. Derivatives on p² cost at most 4√11 H Ω. The frame divergences cost 2×11 Ω², the commutator costs 2Ω² and the two connection products at most (11+1)Ω². Altogether use

    S_R = 4√11 H Ω + (3×11+3)Ω².

The positive matter terms cost at most (g²+w²)/2. Negative tension and the divisor change have the favorable sign, since I'=0 and I''≥0 here. The negative of the pure warp coefficient therefore exceeds 1.5 l²−S_R−4ΩH−(g²+w²)/2. The result exceeds 0.759. The warp Hessian in the driven family is strictly negative. Its mixed block with the complement vanishes.

If H denotes the Hessian before eliminating this independent p and q denotes physical variables, stationarity gives

    H_constrained = H_qq + H_qp (−H_pp)⁻¹ H_pq.

We used the trial response −tr h_int/4 in computing H_qq. This choice removes the adverse principal conformal gradient. Solving the residual constraint adds the nonnegative second term. The argument applies to the constraint projected on the retained trial space, including the specified trace response.

## 7. Scalar duals and units

At nonzero normal momentum the odd purely external three-form can occur. A massive four-dimensional three-form has a scalar dual. Its internal gradient gives a positive mass matrix for the three-form since an odd parameter has no constant harmonic. Use the gauge that absorbs the longitudinal two-form. At quadratic order the terms involving the four-dimensional top form have a positive electric matrix Z_e and a possible term linear in the top form, shifted by a linear functional T of the other amplitudes from the Chern–Simons term. This structure follows also by counting external legs in C∧G∧G around purely internal flux. A term containing the external potential times a four-dimensional scalar derivative can be integrated by parts into this shift. Dualize with a multiplier s_e for the top-form field strength. The electric Legendre transform gives the positive potential

    ½ (s_e−T)ᵀ Z_e⁻¹ (s_e−T).

The positive three-form mass matrix supplies the dual derivative term. On the purely magnetic branch the background electric square vanishes. Take the shifted dual scalar as an independent coordinate and measure it by the square root of its quadratic weight, so its dimensionless Hessian is one. This sign argument requires no estimate of T and makes no kinetic mass claim. It assumes the two-derivative field content and boundary conditions used throughout, with no additional source degrees of freedom. A massive two-form in four dimensions describes spin one. A surviving massless two-form dual and other physical angle shifts preserving all field strengths cost zero. See [Sectors.md](Sectors.md) for the fixed periods and the treatment of the H Wilson angle.

For comparison with the dimensionless Hessian of the driven fields, measure the complementary amplitudes by the Euclidean sum of ‖D₀h‖₂², ‖dc/k‖₂² and ‖D₀a‖₂², divided by u₀², with u₀ the same profile unit as for the driven fields. Use the fitted covariant gradient for the other E₈ amplitudes. The warp is constrained. The Hessian in the complementary neutral sectors exceeds 2×0.99×0.424/8>0.104 and the complementary wall Hessian exceeds 2×0.99×0.078/4>0.0386 in these units, using Q u₀²/I²>0.99. The factor of eight is the largest denominator in x²+y²+z². These choices define an explicit norm on the gauge slice. Eigenvalue magnitudes would change with another norm. The sign conclusion is invariant under nonsingular changes of variables within the stationary trial family.
