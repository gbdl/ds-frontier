# Derivation and checks of the uniform bound

Throughout, a coefficient means the coefficient of t² in the energy on a displacement of size t. Double it for the Hessian. Use the potential and units of [Fields.md](../xy_fibre/Fields.md). This file strips off the common positive factor Q/I² at the stationary point, while including the derivatives of I. Use k=2π/X at the current means as the derivative unit. Spatial integrals are averages in the unwarped coordinate measure, with the two wall images averaged. All exterior norms count one ordered component per index set. Matrix norms are Frobenius unless specified. The external block may be taken flat Euclidean for the static curvature calculation. Its four identical metric factors represent the four-dimensional warp. The four-dimensional Einstein term itself is accounted for by I.

## 1. Define the field space before differentiating

Keep the chart of Fields.md in the original x,y sector. For the new sectors first use the homogeneous center coframe and its dual frame derivatives D₀, divided by k. Use the eigenvalues of the positive **component** Laplacian in that coframe to set the cutoff in physical momentum. This spectral prescription concerns the unwarped reference fields. The fields and the constraints are varied in a finite space. The background includes the entire matched profile. The estimates are unchanged if some retained transverse directions are removed from the new sectors.

**Metric and warp.** In the displaced orthonormal frame vary the internal metric by exp(t h_int) and the external multiplier by exp[t(−tr h_int/4 + p)]. The coefficient functions of h_int obey the reference transverse conditions Σᵢ D₀ᵢ hᵢⱼ=0. Let h consist of h_int and four diagonal entries −tr h_int/4. Then tr₁₁ h=0. A pure p variation changes only the external metric. These new coordinates extend the x,y chart smoothly by taking its moving coframe as the initial frame. They are used for second derivatives as well as first derivatives. The choice of nonlinear chart matters for a finite variational problem if the full, unprojected equations have a residual.

**Forms.** In the reference coframe vary the independent relative internal three-form by t c. Its pullback to each endpoint vanishes. Write f=dc/k, including the derivative of the coframe. Vary the two Cartan potentials by t a in the center coframe, in the same physical normalization as A in Fields.md, on the slice Σᵢ D₀ᵢ aᵢ=0. Put F₁=da/k. Use the transgression of the *displaced* wall connection to specify the induced part of the bulk four-form. This gives a triangular chart for the form and wall variables, detailed in §5 below. Quotient by closed directions in c. In a new sector, a nonzero Fourier label on t,s,u or v gives a homotopy inverse for d on closed forms by contraction with that coordinate vector divided by its Lie derivative. It preserves the relative boundary condition. Thus there is no independent flat internal three-form in these sectors.

At nonzero z level both normal parities occur, including odd mixed metric components and odd tangential three-form components. The reflection boundary conditions and the linear glide and exchange projections are imposed on all fields. We obtain the inequalities on the cover and then restrict. No assumption of the x,y count of 36 is made for a general new sector. The one physical wall has six tangential frame indices. Its translation to the other endpoint can have either sign. There is no independent tower in z for a wall field.

**Edge of the cutoff.** At fixed nonzero t label the horizontal derivatives D₀ₓ ± iD₀ᵧ are oscillator ladder operators. In using the transverse slice one can group horizontal circular tensor indices with oscillator level. Contracting an index by a circular derivative changes level by one, compensated by removing the opposite circular index. Equivalently assign weights ±1 to circular slots, with signs chosen so that divergence preserves level plus total slot weight. The other derivatives have weight zero. The constant twist has one x and one y in the antisymmetric area form, hence zero weight. Take whole such groups meeting the cutoff, including the corresponding scalar and gauge-parameter slots. The span of levels in a group of tensors of rank at most four is at most eight steps. The estimates allow twelve, including a derivative. Both signs of the t label are included with conjugate conventions. This avoids forcing individual tensor components to vanish on only one side of a ladder step. One can instead use the transverse subspace with a sharp component cutoff. For zero t label use ordinary Fourier transversality.

The choice is a reference gauge slice, as in the x,y calculation. A useful check of its nondegeneracy for the new metric sector uses the symmetric reference gradient of a one-form ξ. With unit component gradient, integration by parts gives its squared norm at least (1−0.2/3200)/2, allowing for the commutator in §5. In the displaced orthonormal frame the symmetric gradient changes by less than 0.06+Ω/0.95 in norm, using the inverse-frame difference and the connection bound in §3. This is smaller than the reference lower singular value. Pairing with the reference symmetric gradient thus still gives an invertible projected gauge condition. The normal component of ξ is odd. Infinitesimal diffeomorphisms also act on flux, sources and warp, so the metric gauge is fixed first. The static chart specifies a regulated density fixed in these coordinates. This finite calculation should not be identified with diagonalizing the full constrained equations on the localized geometry.

**Why no new displacement is needed.** In the proposed leading action, all coefficients at an x,y configuration are independent of t,s in the invariant frame. They are invariant under the half-period translations of u and v. This includes the translated regulators, flux and Cartan field strengths. For the wall use the transgression, which only needs these field strengths. The x,y displacements depend on x,y. A new neutral sector has a nonzero signed pair (n_t,n_s) or a nontrivial u or v half-translation character. Indeed each of |n_u|, |n_v|, |n_z| is at most one, and the bulk condition n_u+n_v+n_z+n_t+n_s even fixes |n_z| from the others. The wall has no z label. This proves zero slope, including in the new warp, and zero mixed second derivative with the x,y family. Use orthogonality on the cover even though the glides can exchange opposite labels. At quadratic order in real fields one sums the Hermitian pairings of signed labels. The different u,v **parities** decouple, allowing arbitrary mixing within each. Couplings to the other wall generators vanish by the invariant trace on the Cartan background. This uses classical locality and the specified homogeneous Casimir approximation.

## 2. Two inequalities on waves

Write r=1/3200. For any new component w in one signed fibre and u,v-parity block we use

    ‖w‖₂ ≤ r ‖D₀w‖₂,       ‖w‖∞ ≤ M ‖D₀w‖₂,       ‖w‖∞ ≤ T ‖w‖₂.

At the largest cutoff M<0.324 and T<5156. These estimates include superpositions. They hold in sums of squares over components. Apply them within each block, then add quadratic estimates. Taking a single peak bound over every fibre label at once would lose this advantage.

To reproduce them, let L² be the cutoff squared plus twelve oscillator spacings for the largest possible |n_t|=12. A spacing in squared momentum is 2×4×2π|n_t|/(X₀Y₀). The padded cutoff is below 0.06201. In a fixed block there are at most n short sign choices at the following minimum transverse masses m in Planck units.

| Number of nonzero u,v,z labels | n | m |
|---|---:|---:|
| 0 | 1 | 0.01230 |
| 1 | 2 | 0.0319 |
| 2 | 4 | 0.0465 |

For the wall omit z. Three labels cost too much. The first m uses the shortest nonzero fibre momentum. The other two bounds follow from the smallest circle gaps and their sum in quadrature. The bounds hold also for differentiated wall two-forms using the padding.

For each short and signed fibre label the x,y problem is a unitary line bundle over a rectangle. The shifts from the u,v shears are constant gauge potentials there. In unit-volume normalization its heat-kernel diagonal is bounded by

    H(v)=exp(−m²v)(1+X₀/√(4πv))(1+Y₀/√(4πv)).

For example, periodize the planar magnetic heat kernel. The absolute value has prefactor B/(4π sinh Bv) and Gaussian exponent −B coth(Bv) times squared distance divided by four, with B the constant horizontal magnetic frequency. Both are bounded by their free Gaussian values. All image phases have modulus one. Poisson summation gives the free rectangular Fourier sum, bounded by one plus the Gaussian integral in each coordinate. This reasoning also applies at B=0. Cauchy–Schwarz in the eigenfunction expansion bounds the squared peak per unit gradient by the diagonal sum of k²/λ over λ≤L². Since 1/λ≤exp(0.4)∫_{0.4/L²}^∞ exp(−vλ)dv on those eigenvalues,

    M² ≤ max n k² exp(0.4) ∫_{0.4/L²}^∞ H(v) dv,
    T² ≤ max n exp(1) H(1/L²).

Use the right sides for the bounds. The integrals are evaluated with erfc and the exponential integral in peaks(). This is the only estimate here sensitive to how many new waves can add coherently at a source. For the restriction to a wall use also ‖w|wall‖₂≤2r ‖D₀w‖₂. At fixed signed tangential labels at most two normal signs contribute, by orthogonality and Cauchy–Schwarz.

## 3. Bounds on the actual displaced geometry

Use μ=K^(2/3) L_w² for the eleven-volume weight, where L_w=1+p_xy. The external metric multiplier before the new displacement is U_w=K^(−1/3) exp(−τ/2)L_w. The wall volume weight is K^(1/3)L_w² exp(−b_zz). The plane volume weight is L_w²/K. These follow by determinants of the coframes in Fields.md. Write E for the displaced frame derivative divided by k and ω for the corresponding spin connection in the same units.

Here are details for checking setup(). All caps on the x,y displacement and its mean values are tested in run.py. The original gradient displacement is below s=2.3×10⁻⁷. The peak amplitude is at most 2s and each peak gradient at most d=2070 Dmax s<0.00050, by the covering Fourier sum. The same bound d works for a differentiated relative form or a curl without its algebraic twist, by the exterior symbol at each Fourier wave. Log lengths change by less than ε=0.00004 and the three shears by less than 3×10⁻⁷. In a coframe with the fixed fractional shear absorbed, each off-diagonal change from a mean shear is at most exp(ε)(3×10⁻⁷+0.001×2ε). The fitted fibre connection correction costs at most fit×P/2 by integrating the Fourier series on even x harmonics, since the change in its twist is f(T₀+M₀). Here fit and P denote scalar bounds from source.py. The additional coframe strains and shifts cost at most 20s including products. Factoring the powers of K on the left of the coframe, the matrix and its inverse differ from identity by at most exp(0.00010)−1, by multiplying these near-identity factors. The numerical inequalities reserve exp(0.001) for the products, including the external and wall determinants.

In particular √μ E has principal diagonal (1 on the five base indices, √K on the two fibre indices) with the small frame errors just bounded. Its singular values lie in [l,H]=[0.94,1.02]. Its Frobenius distance from the center derivative matrix is at most v₀=0.09. Thus the raw displaced divergence of h has weighted norm at most v₀ per unit reference gradient. In the weighted squared norm of a four-form the K powers are K^(j−2) for j fibre legs. For a wall two-form they are K^(j−1). The resulting squared weights on center forms are in [0.92,1.30] and [0.95,1.05] respectively. Use 0.889<K<1.031 everywhere and 0.98<K<1.02 on the wall.

The connection bound per unit reference gradient of w is

    ‖√μ |ω| |w|‖₂ ≤ Ω = 2.5 × 0.033 M + 0.6 r .

To verify it, write the connection by the Koszul formula in orthonormal frames. Its Frobenius norm is bounded by 3/2 times the norm of the coframe derivatives deᵃ/k with both orders of each antisymmetric pair counted. The K powers on the eleven coframe legs are five times 1/3 and six times −1/6. Their cost is at most (3/2)√2 √(5/9+6/36) H |D₀K|/K. The localized rms gradient is below 0.033 by the Poisson energy identity in source.py, including the fitted correction and x,y displacement. Allow the small mean-frame conversion inside the 2.5 factor. For the other derivatives use the twist below 0.1 and the strain, shift and external log gradients. For a strain derivative use ‖(D exp b) exp(−b)‖≤exp(2‖b‖)‖Db‖, likewise for d_fibre, and |Dτ|≤√2‖D d_fibre‖. The external legs each cost at most |Dτ|/4+|D L_w|/(2L_w). Summing these, the derivative of the connection shift and the residual frame factors costs at most 20d beyond the twist. Multiplying by 2 covers the K scaling and conversions of up to three legs. Thus (3/2)√2×2(0.1+20d)<0.6. This separates the large localized gradient from terms that can use the small rms bound r.

The four-form G/k in center units has a rough part of rms below 0.033 and a smooth part of peak below 0.12. Use the transverse fitted Y*=−⋆dK* for the rough part. Bound the wrapped flux and all displacements in peak norm from the coframe and the wall lift of Fields.md. The wall field strength in the same wall units has peak below 0.0024. The estimates for these changes appear in change and curl in setup(). Consequently the weighted multiplier norms of the background four-form and wall two-form on a unit-gradient bulk displacement are at most

    g = √1.30 (0.033 M + 0.12 r),      w = √1.05 × 0.0024 × 2r .

## 4. Metric and tension

For these estimates use the original curvature, flux, tension and wall terms before completing any squares. In particular the bare flux term is +¼‖G/k‖² with the eleven-volume and inverse-metric weights, and the bare wall term is +¼‖W‖² with the wall weights. There is **no second copy** of the endpoint term from completing the squares. Through the wall lift, the bare calculation includes precisely the changes in four-form required by the boundary condition. The Poisson profile and the x,y solution still use the complete-square construction.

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

At p=0, the weight in the Einstein divisor I is multiplied by exp(t tr h_int/4). The first derivative vanishes by the selection rule. Thus the correction to the stripped coefficient is −N I''/I. Use 0<N<10⁻⁵ from the x,y energy and profile majorant, I>0.999 and I''/I≤2r² per unit squared gradient by the trace inequality and K L_w exp(τ/2)<1.04. The classical N alone enters since the leading Casimir function is already in Einstein frame and depends only on the means.

For x=‖D₀h‖₂/√8 the total lower diagonal so far is

    (l−2Ω)² − 2v² − 2R_h − 8(0.0093/2)1.14 M² − 8×10⁻⁵×2r².

## 5. Flux, wall and their mixing

Put y=‖f‖₂/2 and z=‖D₀a‖₂/2. The letters x,y,z here are sizes. They have no spatial index. For the exterior derivative of a, contract the crossed terms in the antisymmetric gradient by parts. The reference divergence is zero and the only commutator is the x,y twist times a fibre derivative, with coefficient less than 0.1. The resulting squared norm differs from the squared component gradient by at most 0.2r times that gradient squared. Differentiating the coframe itself costs at most another 0.1r in norm. Thus

    a₀‖D₀a‖₂ ≤ ‖F₁‖₂ ≤ a₁‖D₀a‖₂,     a₀=0.999,  a₁=1.001.

Expand the total bulk flux as G/k + t(f+j₁) + t²j₂. Modulo a relative exact change, the transgression primitive on the wall is proportional to tr(2t a∧W + t²a∧F₁), where W is the displaced background. Extend affinely in the normal coordinate between the two signed endpoint primitives. The normal change has coefficients given by the endpoint averages of tr(a∧W) and tr(a∧F₁)/2, with the normal leg last. The tangential change has the signed endpoint interpolation of tr(2W∧F₁) and tr(F₁∧F₁) times b=kZ/8. These factors follow by differentiating the primitive as in Fields.md. The two endpoints can be translates of one another. Averages and interpolation cost at most one by convexity in either measure. Changes of the normalized normal leg cost at most 1.001. The wedge of a one-form with a form costs at most the product of norms. For two two-forms use √6<3. Thus

    ‖j₁‖₂ ≤ j ‖D₀a‖₂,      j=1.001×0.0024 (r+6b a₁)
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

For the remaining E₈ generators use the [separate calculation](../xy_fibre/Sectors.md). In [wall062.py](../scope062/wall062.py) the larger peak gradient is used throughout. In the unweighted change of magnetic spin one integration by parts puts the derivative of the displacement C back on the test waves. The sum on the other leg vanishes by their fitted Coulomb condition. Thus this term uses the small amplitude of C. The commutator and the algebraic twist are retained as detailed in the code. The net lower coefficient exceeds 0.04 in units of Q‖Da‖²/(4I²).

## 6. Independent warp constraint

Vary the external multiplier by exp(tp) at fixed internal fields. The eleven-scalar curvature of the warped product is R₇−4Δ₇ log U_w−5|d log U_w|², with derivatives in k units. Expanding the volume factor exp(2tp) and integrating by parts gives the Einstein coefficient

    ∫ μ [−p² R₁₁ + 2p E log U_w · Ep − (3/2)|Ep|²].

For ‖D₀p‖₂=1 the mixed term costs at most 4ΩH by the external spin connection. For the integrated scalar curvature use the frame formula in §4 and contract the two index pairs. Derivatives on p² cost at most 4√11 H Ω. The frame divergences cost 2×11 Ω², the commutator costs 2Ω² and the two connection products at most (11+1)Ω². Altogether use

    S_R = 4√11 H Ω + (3×11+3)Ω².

The positive matter terms cost at most (g²+w²)/2. Negative tension and the divisor change have the favorable sign, since I'=0 and I''≥0 here. The negative of the pure warp coefficient therefore exceeds 1.5 l²−S_R−4ΩH−(g²+w²)/2. The output at 6.2% is 0.82573 rounded. The x,y warp already has the strict negative sign and there is no cross block with the x,y sector.

If H denotes the Hessian before eliminating this independent p and q denotes physical variables, stationarity gives

    H_constrained = H_qq + H_qp (−H_pp)⁻¹ H_pq.

We used the trial response −tr h_int/4 in computing H_qq. This choice removes the adverse principal conformal gradient. Solving the residual constraint adds the nonnegative second term. The argument applies to the constraint projected on the retained trial space, including the specified trace response.

## 7. Scalar duals and units

At nonzero normal momentum the odd purely external three-form can occur. A massive four-dimensional three-form has a scalar dual. Its internal gradient gives a positive mass matrix for the three-form since an odd parameter has no constant harmonic. Use the gauge that absorbs the longitudinal two-form. At quadratic order the terms involving the four-dimensional top form have a positive electric matrix Z_e and a possible term linear in the top form, shifted by a linear functional T of the other amplitudes from the Chern–Simons term. This structure follows also by counting external legs in C∧G∧G around purely internal flux. A term containing the external potential times a four-dimensional scalar derivative can be integrated by parts into this shift. Dualize with a multiplier s_e for the top-form field strength. The electric Legendre transform gives the positive potential

    ½ (s_e−T)ᵀ Z_e⁻¹ (s_e−T).

The positive three-form mass matrix supplies the dual derivative term. On the purely magnetic branch the background electric square vanishes. Take the shifted dual scalar as an independent coordinate and measure it by the square root of its quadratic weight, so its dimensionless Hessian is one. This sign argument requires no estimate of T and makes no kinetic mass claim. It assumes the two-derivative field content and boundary conditions used throughout, with no additional source degrees of freedom. A massive two-form in four dimensions describes spin one. A surviving massless two-form dual and other physical angle shifts preserving all field strengths cost zero. See Sectors.md for the fixed periods and the treatment of the H Wilson angle.

For comparison with the dimensionless x,y Hessian measure the new amplitudes by the Euclidean sum of ‖D₀h‖₂², ‖dc/k‖₂² and ‖D₀a‖₂², divided by u₀², with u₀ the x,y profile unit. Use the fitted covariant gradient for the other E₈ amplitudes. The warp is constrained. The new neutral Hessian exceeds 2×0.99×0.52/8>0.12 and the complementary wall Hessian exceeds 2×0.99×0.04/4>0.019 in these units, using Q u₀²/I²>0.99. The factor of eight is the largest denominator in x²+y²+z². These choices define an explicit norm on the gauge slice. Eigenvalue magnitudes would change with another norm. The sign conclusion is invariant under nonsingular changes of variables within the stationary trial family.

## 8. Two-sided check of the smallest active curvature

This step is optional for positivity. Use the unscaled eleven mean coordinates of Fields.md, append the rescaled exact-flux scalar e, and use the x,y gradient coordinates χ. The two active estimates A,C and the mixed ceiling J from test_joint/test_profiles give a lower bound in the original mean units from the smaller eigenvalue of

    [ A/64    −J/8 ]
    [ −J/8       C ] .

This comparison follows by first bounding the quadratic form in rescaled mean coordinates, then comparing norms with ‖R‖≤8. It does not involve replacing the negative cross term alone by one of smaller magnitude. The value is about 0.0137 at all eight cutoffs. To understand the lowest eigenvalue itself, use a second comparison.

The x,y Cartan action is invariant under changing the signs of the nonflat Wilson amplitude β and all H profiles together. The odd fields vanish at the unique x,y stationary point. The warp is even, so its Hessian correction vanishes in the odd sector. On the remaining x,y variables replace 8 by 3.5, the norm bound for the first ten means and the decoupled e. The lower bound there exceeds 0.06. The added sectors have the larger bounds of §7. Thus a trial direction of curvature about 0.01638 in the odd sector will give an upper bound below the floors of all the other active sectors.

In the odd sector write d for the β diagonal and j for the norm of its entire mixed block with the profiles. The profile Hessian is at least C. If d₋≤d≤d₊, the least eigenvalue is between

    (d₋+C−√((d₋−C)²+4j²))/2    and    d₊ .

The upper bound uses pure β. To reproduce d and j in lowest.py use the following steps.

* At fixed other means and zero H amplitude the homogeneous comparison gives
  `Q [w₁²/2 + 16 r₃(r₃−ℓ d_x d_y)/79966]`,
  where w₁ is the coefficient of β in W₀. This follows by differentiating the homogeneous wall and electric flux squares twice. The two scale prefactors Qw₁² and Qr₃² have negative log-length exponents (3,3,1,1,1,1,2) and (3,3,1,1,3,1,3). Bound their changes by the corresponding row combination of R times the proved mean displacement. Allow either sign of the tiny shear correction. This gives b₀,b₁ in the script.
* At zero profiles the only extra factors are the two variance multipliers of Estimates.md. They are independent of β. Indeed the fitted twist and the Poisson source use magnetic components, and the varying electric component has an x leg in common with the twist. Both homogeneous contributions to the second derivative are positive. Thus the error in the diagonal at zero profiles costs at most Jerr₀ b₁.
* The degree-one profile terms and their first two derivatives were already bounded by the series ln in test_joint. Divide by R[10][0] per β derivative. For degrees ≥2, recompute the same positive-series bound on N/I² allowing only β to vary, keeping all other means fixed. Only the wall background gets a linear increment in this comparison, and the wrapped mismatch and flux get quadratic increments. Bound those coefficients by w₁ exp(3 shift) and (16r₃/79966)exp(3 shift), with the respective fit factors. Here shift bounds the rescaled mean displacement. Multiply the resulting series at profile radius 0.006 by 544000 (s/0.006)². This gives rem, since Q<544000. A derivative in a profile costs at most 2/s by the positive-series argument of Estimates.md. Here s is the computed gradient displacement bound at each cutoff.

At 6.2% these corrections to the homogeneous β diagonal are bounded by 3.49×10⁻⁷, and the mixed norm j by 0.000154. The two-sided interval in the reader guide is rounded outward and asserted separately for every cutoff. The interval includes uncertainty in the stationary point. Tiny changes in its endpoints are changes in the estimates, so they should not be interpreted as measured eigenvalue shifts. The common interval limits the total possible variation in the sampled range. It supplies no asymptotic convergence theorem.

## 9. What changes at the next threshold?

At 2×2π/Z₀≈0.06395 the even normal harmonic becomes available with all other short labels zero. It has the same symmetries as the x,y modes. The localized source and the wall can force it, and it can mix with the x,y family. The [even z calculation](../even_z/Reader.md) gives the stationary-point error and mixed-block estimate for the additional even modes. Conservation of fibre momentum still protects nonzero fibre blocks in the specified action. The heat-kernel estimates can be recomputed with more short labels. An increase in the adverse bound by this procedure would not by itself indicate an instability.
