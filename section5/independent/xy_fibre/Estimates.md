# Derivation of the bounds

This file follows the order of the code. It explains the analytic inputs, in particular the inequalities that replace a spatial grid near a plane. The final argument uses only the block estimates in [Reader.md](Reader.md).

## How to read the series in the scripts

A positive series bounds absolute Taylor coefficients, with the factorials included. For a vector, bound the norm of each coefficient. The bounds can also be used for different unit directions in different derivative slots. To see this, use the product rule and average over permutations in each symmetric multilinear Taylor coefficient. For a product, the coefficients of the scalar bounds convolve. For matrix exponentials, expand the exponential and use operator norms of the factors. In this file and the code y as a vector denotes the rescaled mean fields, called ξ in the guide. The wave coordinate y and its Fourier index n_y are independent of this notation. We use t for a unit displacement in the rescaled means. We use s for the size of the original profile coefficients, including p. Bounds on terms of positive order in s include the factors of s. Except where indicated, norms of functions are rms with the normalized bulk or wall measure.

## 1. Homogeneous Hessian

The comparison energy F₀ is Q (|P|²+|W₀|²)/4 minus the homogeneous Casimir term. Here P=(E₀,M₀+T₀). The script means.py differentiates the homogeneous energy in the eleven original rescaled coordinates. Extend the coordinate change by the identity on e, as defined in Fields.md. The homogeneous comparison just adds e²/2, so the center Hessian appends a unit diagonal entry and zero off-diagonal entries. The error and higher derivatives obey the same bounds. The uniform mismatch bounds now include the additional electric component, majorized by √(2/Q_center) v exp(6v) with v=radius+t. All mean derivatives in the estimates cover this twelfth direction. At the center the Hessian is within 0.00001 of the identity in operator norm (including the sum tail). On the full ball it exceeds 0.98. To check this, compute the first three derivative tensors at the center and use

    Hessian drift ≤ radius × ‖third derivative at center‖
                    + radius² × sup ‖fourth derivative‖ / 2.

The finite-sum tensors use the Frobenius norm to bound the operator norm. The multilinear norm suffices for the omitted terms and the fourth derivative. The latter comes from an absolute series bound. For the small difference a−ℓ, factor out the exponential of the rate of a and use the much smaller relative rate of ℓ/a, verified to be below 0.021. This preserves the cancellation also for the derivative estimates. All rates in the code are Euclidean norms of rows or sums of rows of R.

### Winding sum

The five half-integer indices run over the short directions. For centre lengths and shear the squared distance is the sum of the squares of

    U n_u, V n_v, h = F(n_t−5n_s/6) + d_w W n_s, w = W n_s, Z n_z.

Four independent sign reversals yield the factor 16. The summand is proportional to distance to the power −11. To compute derivatives cheaply, store its moments against the five squares and the one product hw, each divided by the squared distance. These six ratios suffice because under a change of geometry the new h is a linear combination of h and w. For the relative change z of squared distance, expand (1+z)^(−11/2) through cubic order. The routine line uses the signed polynomial. Polarizing its Taylor coefficients gives the full tensors. For instance the off-diagonal Hessian entry is the quadratic coefficient on eᵢ+eⱼ minus the separate coefficients on eᵢ and eⱼ.

The integer cutoff in winding.py uses a template ellipsoid of radius 4200. At the center the physical distance dominates the template distance. Unfold the signs and tile space by rectangular cells of side lengths U,V,F,W,Z with the F rows translated by the shear. The cell radius is less than 660. Consequently the number of points within distance r is at most (8π²/15)(r+660)⁵/(UVFWZ). Integrating this bound against 11 r⁻¹² from 4200 to infinity bounds the entire omitted value.

At any point of the ball the short log-length rates are below 1.32, the shear is below 0.001 in absolute value, and its rate is below 0.021. For the transformation of the five-vector above, the diagonal derivatives of order j have norm at most 1.32ʲ. The single off-diagonal derivative is at most 0.002 × 1.32ʲ + j × 0.021 × 1.32^(j−1). Their sum is at most 1.5ʲ for j≥1. Thus the relative squared-distance change is bounded coefficientwise by exp(3t)−1. Including the volume factor gives the series

    exp(7t) (2−exp(3t))^(−11/2).

Multiply the omitted center value by its coefficients to bound the omitted derivatives. For the fourth derivative use the bound 1.1 for the whole winding magnitude throughout the ball. This controls the full homogeneous sum, with no assumption on derivatives of a profile-dependent Casimir energy.

## 2. Localized background

The density ρ has mean one, with 32 identical translated distributions centered at the points with each coordinate 1/4 or 3/4 in the five-dimensional covering torus. The bare mean-zero h satisfies Δh=c(ρ−1), c=32q/(XYUVZ). The matched fields use K*=1+h+δK, Y*=−⋆₅dK*. Retain the first 10,000 nonzero pairs of pure-x harmonics of h in f. Higher pairs may have any fixed even filter between zero and one. This is a background fit. The independent profiles use the two-dimensional sets in modes.py.

The changes in flux and twist give P*=(1+f)P. The change in the Bianchi source in derivative units is, up to orientation, f (M₀+T₀)·M₀. The inverse second derivative on nonzero x harmonics costs at most 1/4. Thus the absolute Fourier coefficient sum of δK and its derivatives are bounded by the series delta in source.py. On the wall use W*=g_w W₀, where g_w is the mean of K* at fixed x on the wall divided by the full wall mean m. This preserves magnetic periods.

### Fourier and pointwise estimates

The nonzero coefficients of h are −c ρ_n/λ, with λ=|l|² and

    l/(2π) = ((n_x−n_u/2)/X−d_x n_u/U,
              (n_y+n_v/2)/Y−d_y n_v/V, n_u/U, n_v/V, n_z/Z).

The normalized density is fixed in these coordinates. Its Fourier coefficients have magnitude at most one and vanish unless all five indices are even. For a unit mean step write l'=D l, l''=E l. The first derivative matrix has diagonal entries given by minus the log-length rates and two extra entries −d_x'+d_x(log U−log X)' and −d_y'+d_y(log V−log Y)'. The second has the squared rates on the diagonal and two extra entries bounded by 2×0.021×1.32+0.001×8. Thus ‖D‖op≤2.5, ‖D‖F≤4, ‖E‖op≤6. This gives |λ'|≤5λ, |λ''|≤25λ. The log rate of c is below 6. Consequently the Fourier multipliers for the first two derivatives of h cost at most 11 and 180 relative to h. For l/k the derivative costs relative to |l|/k are at most 5 and 25. These estimates also apply to mixed second derivatives by the product rule or polarization.

Two short estimates control the pointwise norms needed to differentiate inverse powers of K*.

* **At the center.** Start with uniform radius-16 balls. Write h as the integral of −c exp(vΔ)(ρ−1) over heat time v. Up to v=64 use the maximum principle. For larger v the absolute Fourier sum of the integrand is bounded by c times the product over X,Y,U,V,Z of (1+length/(4√(πv))), minus c. Sum the shifted Gaussian rows first. Each is at most the unshifted sum, bounded by one plus the Gaussian integral. After v=135000² use exponential decay with gap 4π/X. This is the function long. Replacing a ball by another radial density of the same charge changes its Newton potential only inside the ball of radius 16, up to the constant enforcing zero mean. A single pole has magnitude π/r³. Filling a central ball at the maximum allowed density gives a center potential bounded by 5π(63/8)^(3/5)/(2 × 7³). The mean-subtraction error is at most the total ball volume fraction times the sum of the two center bounds.
* **When the means vary.** Split the differentiated heat integral at v=4. On the short part the L¹ norms of the first and second Gaussian derivatives are bounded by 6 and 300. For detail, the inverse transform of v lᵀB l exp(−v|l|²) has L¹ norm ≤‖B‖F/√2 for symmetric B, by the variance of a centered Gaussian quadratic form. Periodizing cannot increase that norm. Use B=D+Dᵀ for the first derivative. For the term quadratic in λ' use two kernels at time v/2 and convolution, costing at most 4×6². The λ'' term costs at most 25√(5/2). On the long part differentiate exp(−4λ)/λ. With x=4λ use (1+x) exp(−x/2)≤2 and (2+2x+x²) exp(−x/2)≤6. Integrate the same Fourier envelope starting at time 2. The script enlarges all lengths and the source coefficient by safe factors over the whole ball.

This proves 0.89<K*<1.03 and the peak derivative bounds 5 and 300. The rms gradient of h in k units is bounded using ⟨|∇h|²⟩=−c⟨hρ⟩. The gap away from the pure-x row is at least 4π/Y. The rms of the off-x part is therefore bounded by the rms gradient in k units times Y/(2X). Its wall trace costs an additional kZ times that gradient, by comparing the wall value to the z average and integrating the absolute z derivative. The same argument works for the differentiated Fourier coefficients. Orthogonal projection removes the x slice mean when desired. The series off bounds the off-x part in either measure, including two derivatives. G bounds the full bare gradient in derivative units. The pure-x coefficient sum is bounded by cX²/48 and its rms by this bound divided by √5, from the sums of n⁻² and n⁻⁴. The omitted row tail is bounded using the integral of n⁻². The z-only row bounds |m−1| by cZ²/48.

## 3. Constant and linear terms in the profiles

At each y expand the energy in the independent profiles. The error relative to F₀ is split into a constant term, a linear term, and a remainder of degree two and higher. The script bounds the error and its first two y derivatives over the entire trial region.

At zero profiles write K=K*. In the bulk let g=1+f, r=g−K. On the wall use g₀ equal to the x slice mean of K, r=g₀−K and g_w=g₀/m. Then

    ⟨g²/K⟩ = 1 + ⟨r²/K⟩
    ⟨g_w²/K⟩_wall = 1/m + ⟨r²/K⟩_wall/m².

These are the only corrections to F₀ at zero profiles. In source.py the series res bounds the rms of r and its derivatives. J bounds the variance in either measure by two rms factors and the peak inverse weight. Jerr also includes the wall mean. Multiplication by Q (|P|²+|W₀|²)/4 gives err in joint.py. Keeping the small squared residual is important for bounding its derivatives.

### First derivative in an axial profile direction

Use a unit test vector in the original gradient norm. In the bulk write j=g/K and on the wall j=g_w/K. Differentiating the action in Fields.md in a physical direction gives Q/4 times

    2P·⟨j δP⟩ + 2W₀·⟨j δW_eff⟩_wall
    − |P|²⟨j² η⟩ − |W₀|²⟨j² η⟩_wall − S⟨K tr d⟩,

where S=|P|²⟨g²/K⟩+|W₀|²⟨g_w²/K⟩_wall. The transverse square gives zero in this formula for every y. For these axial variations alone strip the common x leg off E, T and the wall field, and identify magnetic components with three-vectors on y,u,v. Then δP has components

    R_mix − d g E₀ − g E₀(b₃+B 1),    Dw + d(T−M₀) + (M₀−T)b₃.

Write b₃ for the y,u,v block, B=bzz, J for the two fitted twist rows acting from fibre to base, and D for the x derivative in k units. R_mix is the mixed block of the linearized relative flux, transposed. The wall test δW_eff is the base projection of DA+AJ minus g_w W₀(b₃+B 1/2). These numerators depend only on x. A bar denotes slice average. The exact identity

    bar(j−1) = [bar r + bar(r²/K)] / g

bounds its L¹ norm in x by sl in the script. On the wall apply the identity first with g₀, for which bar r=0, then divide j by m. The rms of j−1 is bounded by t1. This gives t2 for the L¹ norm of the slice average of j²−1.

Products of the fits with undifferentiated test functions have a useful factor 1/2. The fits have period 1/2 in x. The projection of a mean-zero test function onto the even harmonics has rms at most half its gradient norm. Constant coefficients integrate to zero. For δP the varying part of the twist on c costs 2|P| times the rms of f, before the factor 1/2. The varying strain costs √(3/2)|P| times that rms, using ‖b₃+B 1‖op≤√2 ‖b‖F and the normalization of b,d. These use separate input columns, so their combined coefficient is at most √(4+3/2)<2.5. The varying wall lift costs |W₀| times the rms of g_w−1. In the wall variation the corresponding twist and strain coefficients are 1 and 1.1.

For terms multiplying bar(j−1), separate the undifferentiated fields from the derivatives. The undifferentiated components have peak at most 2, divided by √2 for b,d, at any finite cutoff. The twist on c costs at most twice the twist norm. The lift costs one wall norm. The strain coefficients are bounded by the Frobenius norms as above. This gives the factors 4,2,3 in pp and wp. The normalization term uses ‖tr d‖≤1/2 on the even harmonics.

### Removing the level count

The differentiated components of δP have combined rms at most one, as does the differentiated part of δW_eff. Therefore they cost at most the **rms in x of bar(j−1)**, by Cauchy–Schwarz. This replaces the only use of a derivative peak bound that grew with the number of harmonics.

To obtain this rms bound, first bound the rms of r on every slice of fixed x by 0.029. At the center at most sixteen radius-16 balls can intersect a slice, with total fractional slice volume at most 16 (π²/2) 16⁴/(YUVZ). The change in Newton potential relative to uniform radius-16 balls, less its constant, is supported there. Multiply its peak bound by the square root of that volume fraction. Add the original heat bound, the mean-subtraction constant, the uniform change of h over the homogeneous ball, δK and the fit. This is checked at the end of source.py. On the wall there is no intersection and subtracting the wall slice mean is an orthogonal projection. The same cap works there.

By Cauchy–Schwarz within each slice, the rms in x of bar(|r v|) is at most 0.029 times the full rms of v. This handles r², rr′ and rr″. For the remaining term (r′)² use the peak bound 11 on one factor and the rms on the other. In joint.py the series rr implements these bounds, applicable also with absolute values inside the slice integral. Insert the peak bounds on the two inverse factors in bar(r²/K)/g, or the corresponding expression on the wall. This gives sl2 through second order in the homogeneous displacement. The term from bar r is pure x and bounded by xres in peak norm in the bulk. It vanishes on the wall. The common sl2 bounds either case separately. The resulting v,w include both the undifferentiated and differentiated terms.

For the warp direction differentiate L² and the normalization I². In the bulk expand g²/K=K+2r+r²/K. The K term cancels the leading normalization derivative. Only the pure-x projection of r contributes linearly. On the wall expand g₀²/K the same way, including the factor 1/m². The difference between wall and bulk slice means of K comes only from the off-x part of h. These steps give lp. Adding the two slope norms gives ln, a bound for their joint norm. The y derivatives of every product are included by the same series arithmetic.

### First derivative in the new bands

Half-translation in y preserves the source, fitted coframe, neutral action and trial space. All odd-y slopes at the matched fields vanish identically, including their mean derivatives. The same symmetry holds on any even background. Write the nonzero even rows as n_y=±2j. Use all x frequencies for each such row.

Project the bare h to this row, averaging over u,v. For a bulk pairing also average over z. For a wall pairing take the wall trace. Even summing absolute bounds over all even n_z, the rms in x,y is bounded by

    √2 (c/k²) [B(2jX/Y) + 6 B(2X/Z)],     B(a)=√(a⁻⁴+π/(2a³)).

Indeed the squared denominators for each row sum to at most the central height plus the integral of (m²+a²)⁻² over the real line. This includes every x frequency, so it permits multiplication by x-only factors without losing the bound. For n_z=±2l, l positive, drop the y momentum from the denominator and use B(la)≤l^(−3/2) B(a). The series of l^(−3/2) is at most 3. The code uses the lower ratios and upper prefactor throughout the mean ball. Derivative bounds cost the factors 11 and 180 of the bare Poisson solution. Sum the individual row bounds in quadrature by Parseval. Call this series H. Its constant is below 2.30×10⁻⁶ in every disk. Neither f nor δK contributes to this row.

For a unit gradient step in the union of these bands the field rms is at most a=Y₀/(2X₀), with the usual strain normalization. Pair j−1=(r+r²/K)/g with the test fields, now using j for the weight g/K. For the first term use H by orthogonality of the Fourier rows. Multiplication by any x-only coefficient preserves the row label. For the second term first average absolute values over u,v,z holding x,y fixed. At most eight balls of radius 16 can meet this slice, with total fractional slice volume bounded by 8(4π/3)16³/(UVZ). The same potential comparison used above at fixed x bounds the slice rms of r by 0.043. The wall misses the balls so twice the peak of |K−1| there suffices. Thus the rms in x,y of the slice average of |r v| costs at most 0.043 times the original rms of v. Use v=r,r′,r″. For the additional term (r′)² use a peak cap 11 and the full rms. Here primes are mean derivatives. This gives rr in even_force, including its two Taylor orders. The remaining inverse weights cost Kinv and mi. R and R2 bound pairings with j−1 and j²−1 per unit rms, in either measure. Pure x terms vanish. This step avoids a factor growing as the square root of the number of waves in the force bound.

The first-variation formula has the same structure as on the axis, with the full form operations of Fields.md. The tangential lift has zero pairing with the background wrapped mismatch because the lifted horizontal three-form has no z leg. Its dual has a z leg, absent in the reference mismatch. It is included from quadratic order on. The derivative part of the wrapped variation costs Dmax by the orthogonal Fourier symbols below, and its algebraic terms cost at most [2tw+wm+3(tw+h)]a. For the wall use the extra factor 1.42 for the normalized projection and the algebraic bound [tw+3wm]a. The Einstein divisor uses just the projected K with cost H. For a warp step the projection of K+2r is minus the projection of K, in either measure, before the factor 1/m² on the wall. These bounds are lin and lp in even_force. Add their norms, then combine the axial and even-band bounds in quadrature because their input spaces are orthogonal. This also bounds the first two mean derivatives of the linear functional.

## 4. Coupled profile Hessian

In this section tw, h, pm, wm, gs denote the scalar bounds in profiles.py on the fitted twist, the one-leg flux, the wrapped mismatch, the wall background and the full gradient of K* in k units. They include derivatives with respect to the means. The derivative operator differs from D₀ by at most ε=0.0003 per unit D₀ gradient. Its bound with mean derivatives is Dmax. The curvature of the base and the wall lift are derived in Fields.md.

### Principal terms at zero profiles

Take a general unit physical profile step and split its gradient norm between the strains b,d (length v) and the remaining variables (length w), with v²+w²=1. Keep the positive b,d gradient cost separate. For the remaining square derivatives take out the unperturbed weights 1/K*, 1/√K*, or 1 of each output group. All have lower bound 1/1.03.

In the unweighted integrated norm the derivative terms of the remaining squares have length at least (1−ε)w. To see this, work at one plane wave with wavevector l. The differential wedges l with the form potential. On the center transverse polarizations this is an isometry times |l₀| at the center, and its change costs at most ε |l₀|. In the zero-leg group the dual of the differentiated c is perpendicular to l and Dη is parallel to l. In the one-leg group the dual of the differentiated c has no l leg and the differentiated w has an l leg. On the wall, for two horizontal forms of the form l∧A, their wedge product vanishes. Hence √2 Π₋ preserves their scalar product. Parseval gives the integrated result on all waves. This reasoning does not discard off-diagonal weighted products by a momentum conservation assumption. It uses the unweighted norm only after factoring out a lower bound for the weights.

The algebraic corrections to the first derivatives have norm bounded by strain × v + other × w. The two constants in test_profiles use the following costs.

* For b use 0.71×1.10×(tw+h) on the wrapped term, 2×1.42×gs on the zero-leg gradient, and 2wm on the wall. For a trace-free five-dimensional strain, the sum of any two or three eigenvalues has magnitude at most √(6/5) times its Frobenius norm. The bound on the local gradient uses the peak strain multiplying the rms gradient, and keeps all five gradient components. The three outputs are orthogonal groups.
* For d use 0.36×(tw+h). This strain has only even pure-x harmonics, while every nonaxial harmonic is even heavier. Its rms costs at most 1/(2√2) in the original gradient norm. For the wall, the starting field is purely horizontal.
* For w use h from the moving-frame correction to the zero-leg flux. For c the homogeneous rank-one twist replaces one specific fibre leg by a horizontal area, with cost at most T. The fitted twist correction costs at most twice fit×P.
* For A include the wall twist, the normal transgression and the tangential lift. The twist alone has a common x leg so the wall projector acts isometrically there. Each starting Cartan curvature is simple, so wedging by it costs at most its norm. This gives tw+wm+2 lift×wm×(Dmax+tw). For η the weight derivatives cost at most (pm+wm)/0.89.

Combine column costs by Cauchy–Schwarz. To see the comparison used in the script, absorb the other error first, leaving an unweighted norm at least (1−ε−other)w. For the additional strain error apply

    ‖a+b‖² ≥ (1−θ)‖a‖² − (1/θ−1)‖b‖²,    θ=0.11.

Add the positive independent b,d terms and discard the extra positive trace cost. This gives sigma2 for the combined first-derivative squares, including the b gradient from curvature. The negative divergence correction to the Hessian is at most ε² by center transversality. For each square subtract the bound on ⟨S₀,S₂⟩. The coefficients are generated by majorant with p held fixed at zero. For the Einstein divisor use |I'|≤0.01 by zero means and |I''|≤10 by the amplitude bounds. For the pure warp step I''=0, the nonzero square arguments are proportional to L, and the negative gradient Hessian has magnitude at least 3(1−ε)². This gives the two initial floors.

### Power series away from zero profiles

For unit gradient norm, the peak amplitude costs at most 2, and the peak derivative costs at most peak times Dmax. These follow by Fourier Cauchy–Schwarz with the full covering sum of inverse squared frequencies and the number of frequencies, respectively. The code checks both. To bound the amplitude term, the x-axis sum is at most π²/3 and a pair of rows ±n contributes at most 2(a⁻²+π/a) with a=nX₀/Y₀, by the sum-integral bound. The peak derivative factor is rounded above the square root of the number of covering waves. It enters multiplied by kZ/8 in the quadratic wall lift. In majorant, use these bounds times s, dividing by √2 on strains. The six square series follow the order in Fields.md. In particular,

* The relative flux has a linear normal part, a quadratic normal part bounded using the peak 2s on A, and the tangential part tang in the code. For its quadratic term the product of two two-forms has norm at most √6 times the product of their norms by Cauchy–Schwarz on the six partitions of four indices. The code uses 3. The substitution θ*=θ−w is the exponential of the operator replacing a fibre leg by −w. Its generator norm is at most √2 times the Frobenius norm of w by summing the two contraction/wedge operators. The two-fibre component is unchanged by this substitution.
* The factors exp(3s) bound the wrapped and wall frame transformations. For instance the wrapped generator costs at most 1.10‖b‖+‖d‖, bounded jointly using the strain normalizations. The wall has at most one fibre leg and costs at most 1+2s for the coframe substitution. Include 1.42 for the duality projection on all wall errors. The starting horizontal wall norm is unchanged by normalized projection. For the two-leg flux use 4s for the exponent including the fibre determinant.
* For the fibre strain derivative use the integral over conjugations of Dd and one further base frame factor. For the zero-leg square keep 2(exp(1.42s)−1)gs from the full background gradient throughout the ball. For all inverse weights the Taylor series of 1/K bounds that of 1/√K by the binomial expansion.
* For the algebraic base curvature, each of the three frame factors costs exp(1.42s) and Dh costs at most 2 exp(2×1.42s) times the strain derivative. The two contractions in Fields.md cost (1/8+1/4) times the squared norm. This gives 0.75 L² exp(10×1.42s)(Dmax s)². The divergence contracts only two derivative directions, costing √2 times the derivative norm of the inverse metric. This gives 2 L exp(2×1.42s)(Dmax s)². Add the two explicit warp terms and divide by the positive series bound for the Einstein divisor, removing the constant term of I−1 exactly.

### Uniform estimates from one larger radius

Let B(s) be the nonnegative majorant of N/I² from majorant. At the physical radius s₀=2.45×10⁻⁷, the combined Hessian drift from degrees n≥3 is bounded by

    6 B(S) s₀/S³,    S=0.015.

Indeed n(n−1)(s₀/S)^(n−3)≤6 for every n≥3. For the correction to the mean energy and its derivatives from degrees n≥2 use Q B(S)(s₀/S)² with S=0.006. A profile derivative of that remainder costs at most the same estimate times 2/s₀ since n(s₀/S)^(n−2)≤2. These bounds use the nonnegative coefficients of the analytic majorant at S, including their y derivatives. The auxiliary radii are used only for summing bounds. There is no assumption of a stable solution at those radii.

The series meanerr bounds the full change from F₀. The series ln plus the derivative of the remainder yields the mixed Hessian bound. To express the last inequalities in the joint coordinates, multiply once by u₀ per profile derivative, and also by Q in converting N/I² to the energy. The last steps use the two restoring curvatures and the two-by-two inequality in Reader.md.
