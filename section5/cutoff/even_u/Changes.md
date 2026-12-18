# How to check the extension

The action and conventions are in [Fields.md](../xy_fibre/Fields.md). Its scalar estimates are derived in [Estimates.md](../xy_fibre/Estimates.md). [The normal-harmonic extension](../even_z/Changes.md) gives the relative boundary conditions and the signed-gradient test. [Bounds.md](../bound062/Bounds.md) gives the general eleven-dimensional quadratic comparison, dualization and β estimate. This note replaces the momentum restrictions and numerical bounds in those restricted sectors. The proof uses their local field identities. It does not use the manuscript's stability matrix or assume small mixing between high and low harmonics.

## 1. What can readjust?

Let m,n,a,b,c be the covering indices on x,y,u,v,z. In the fibre-independent sector the reference covector divided by k₀=2π/X₀ is

    (m−a/2−d_x aX₀/U₀, (n+b/2)X₀/Y₀−d_y bX₀/V₀,
     aX₀/U₀, bX₀/V₀, cX₀/Z₀).

Retain the ball of radius Λ/k₀. The coefficients of the background and the Cartan action have half-periods on u,v. The active bulk block has no fibre momentum and even a,b. Endpoint identification then requires even c. A wall wave has no c index. Impose the glides and the normal reflection exactly as before. The half-period shifts of x,y also preserve the neutral coefficient action and its glide restrictions. To find the stationary background one can keep m,n even. For the Hessian include all m,n. Odd m or odd n cannot mix with the β sector of even m,n.

At a=2, b=c=n=0 the shortest wave has m=1. Its negative has a=−2, m=−1. These are odd under the x half-shift. They cannot change the stationary background or the lowest eigenvalue, since the odd-x profiles have a larger curvature. The first even m is 2 because d_x>0. Glide B fixes this momentum with phase +1. The V component in the x,u plane transverse to the wave and the H fibre components have combined index and colour sign +1 under B. Glide A exchanges the two opposite wavevectors. The allowed real waves can now participate. The code moves the squared reference radius in y units by ±10⁻¹² around each crossing and verifies identical sets of all other active labels. The two thresholds are 0.0678139368584 and 0.0678139369609 in Planck units. Their fine separation is a feature of the fixed reference prescription.

Use all five base derivatives in the torus reduction. The metric variables are η, the transverse traceless base strain, the symmetric fibre strain and the two transverse connection shifts. The internal form is a relative transverse three-form, with only its one-normal-leg part at c=0. Keep the independent warp p. The wall has two transverse one-forms A in the Cartans V,H, with five components apiece before glides. For a step of size t write f=dA/k in the fitted coframe, including the coframe derivative. The wall field is W*+tf. In addition to the relative form derivative, the bulk flux in k units gets

    Σ (t A∧W* + t² A∧f/2) ∧ dz
    + (1−4 z_coord) (kZ/8) Σ (2t W*∧f + t² f∧f).

Here dz denotes the unit normal leg and 0≤z_coord≤1/2. The sums are Cartan traces. The translated endpoint uses the same tangential fields for these even labels. This is the variation of the Chern–Simons transgression in Fields.md. Make the same frame substitution and vary all weights and the Einstein divisor as there. The transverse square vanishes at the localized matched fields by Y*=−⋆₅dK*. The wrapped mismatch and the wall curvature remain in both the force and the Hessian. Charge, tension and the Bianchi endpoint term are included in this rewriting.

## 2. Size and force bounds for the new waves

[band.py](band.py) counts intervals of m in each n row by exact integer square roots. The signed short labels have the same counts under independent sign flips with the corresponding reversal of m or n. Write S for their multiplicity. Below 0.183 the absolute even labels are 0,2,4. For each nonzero short triple put

    a₀ = [(aX₀/U₀)²+(bX₀/V₀)²+(cX₀/Z₀)²]^(−1/2).

This bounds rms amplitude per unit gradient. Summing inverse squared frequencies bounds the squared **peak** amplitude. In a shifted row of N consecutive integers with remaining gap g in k₀ units, use

    Σ 1/((m−m₀)²+g²) ≤ 1/g² + (2/g) atan(N/(2g)).

Remove the peak and use the integral over the centered interval of length N. Equivalently, at each height the number above that height is at most one plus the lesser of N and the width of the superlevel interval. For the ordinary x axis use π²/3, excluding the constant. The full squared cap is below 4. For peak derivatives use the square root of the covering count, with the even-index count for the displacement. For rms wall traces, at fixed tangential momentum the nonzero even normal labels cost at most (2+2/4)(Z₀/(2X₀))² in the sum of inverse squared frequencies. Add 1 for c=0, or 1/4 for the stationary subspace, and take the square root. Hence 1.001 and 0.51 suffice even with c=±4.

Mean-dependent derivatives divided by the current k have diagonal ratios with log rates below 2.01. Each extra off-diagonal shear increment is majorized by 0.021 t exp(2.01t)+0.002(exp(2.01t)−1) for a unit rescaled mean step t. Both together fit within exp(2.1t)−exp(2.01t), coefficient by coefficient. Include the 10⁻⁴ mean ball by the factor 1.0003.

For the linear force use the x and xy estimates of [force.py](force.py). For each additional short triple the following reproduces slope().

* Extend x to all integers, count the admitted even y rows per sign, and use the localized Poisson coefficients. The rms bound H is the square root of S times the row count, multiplied by the Poisson prefactor and B((1−ε)/a₀), where B(A)=√(A⁻⁴+π/(2A³)). This is the peak plus integral estimate on a shifted row of squared denominators. The source and Fourier mean derivative factors are the same as in Estimates.md. At the wall add the same prefactor times 6 B(2(1−ε)X₀/Z₀). Indeed all even normal Fourier indices of the localized background contribute, and 2 Σ j⁻³ᐟ² ≤ 6. This gives Hw.
* Set r=g−K*, where g is the fitted x-only numerator. Use the corresponding wall slice mean for g on the wall, before dividing by its full mean. Products r² cost √S times the fixed-xy slice estimate, since every normalized short Fourier character has modulus one. Its Taylor bounds are rr. The projection on a nonzero short triple kills any pure-x coefficient. In g/K*−1=(r+r²/K*)/g the linear term thus costs H times the inverse g bound. Multiplying by x-only coefficients preserves the row. A bounded coefficient multiplying r² can be taken out of the absolute slice estimate. This gives R and R2 as in the normal-harmonic extension. The corresponding wall estimate Rw uses Hw and the inverse full wall mean mi.
* The bulk wrapped variation costs the derivative and strain terms above plus wm a₀ for the normal lift of A. The tangential lift has no linear overlap with the wrapped residual by its leg structure. Keep the full warp, weight and divisor costs and the wall metric/warp pairing 12√2 a₀ wm² Kinv² for each band. On c=0 add 2 Wm × 1.42 Rw (Dmax+tw a₀) for the **independent wall curl**, including the normalized horizontal projector. Constant wall coefficients have zero pairing with these tangential harmonics. No independent wall curl is counted for c≠0.

Use the sum of squares of the separate force bounds under a square root, also for each Taylor order. Their inputs are orthogonal even when the weighted Hessian has cross terms.

## 3. Restoring curvature and the constraint

In [symbol.py](symbol.py) the principal bulk columns for the warp-related variable η, the independent form and the connection shifts are checked together. For a covector l, wedging with l and contracting with l give squared norms summing to |l|² times the input squared norm. Contractions vanish on the transverse slice. Dualized wedges are orthogonal to the corresponding gradient or wedge columns. For two horizontal wall curls f=l∧A and h=l∧B the extra term in the normalized anti-self-dual projection is −⟨f,⋆h⟩=0. Mixed curls keep their ordinary norm. All these Gram identities are quadratic in l. Testing coordinate vectors and their pairwise sums proves them by polarization, including the poles. Impose the quotient after the covering-space inequalities. Bound the spatially varying weights and algebraic terms as in Estimates.md.

Two changes in [profiles_u.py](profiles_u.py) are useful.

* The integrated divergence in the curvature series costs at most √2√5 < 4 with five derivative directions.
* For the quadratic pairing of the starting square argument S₀ with the degree-two coefficient S₂, only the wrapped and wall arguments have nonzero S₀. These two S₀ values have **peak** bounds even inside the regulator. Each product in S₂ needs only two rms factors by Cauchy–Schwarz. An undifferentiated factor costs at most r=1.001, or 0.51 on the stationary subspace, even on the wall. A derivative costs Dmax in its own measure. The wall curls in the lift extend into the bulk by a bounded affine function. Thus for this pairing alone one may use the same series with radius multiplied by r, derivative cost divided by r and derivative peak factor set to one. A two-direction peak cost 2 per undifferentiated factor becomes 2r, still conservative. This explains ss2. The localized gradient in the linearized transverse square still uses its original rms bound times a peak strain. All higher profile degrees still use the full peak factors. The parameter in the elementary strain inequality is 0.085 on the stationary subspace and 0.11 otherwise.

The signed gradient is (F_ξ,F_χ,−F_p). The physical/warp cross terms cancel in its symmetric derivative. Use the two restoring floors and test the force on the boundary of the product of the mean and profile balls. The signed gradient points outward on each boundary face, which gives a zero in the interior by the finite-dimensional fixed-point theorem. The positive mean curvature and positive determinant of the mean/profile comparison give strict monotonicity and local uniqueness. The profile displacement in original gradient units is at most u₀² ln[0]/stationary. Undifferentiated departures in the new |a|≥2 modes, including the independent wall amplitudes, have joint rms below 5.76×10⁻¹² in their field units by the short gap. This measures departures from the matched configuration at the shifted means.

At the joint zero, projection of the independent warp equation gives the physical Hessian

    F_qq − F_qp (F_pp)⁻¹ F_pq,

where q denotes physical coordinates. The trial warp response is built into the metric variables. The negative upper bound on F_pp makes the correction positive semidefinite. Simultaneous reversal of β and the H connection fixes the stationary point. It removes all warp mixing in that odd sector and makes the β Rayleigh upper bound valid for the constrained Hessian as well.

## 4. Uniform bounds for all other modes

Use [bound_u.py](bound_u.py) for the blocks of Bounds.md. At the displaced stationary point the half-shifts of u,v and the two signed fibre labels are still good selection rules on the neutral cover. At fixed fibre labels and u,v parities the normal parity is fixed by endpoint identification. The larger space allows many different absolute short indices to mix. For each signed fibre pair and parity class sum the **squared** heat-kernel estimates of Bounds.md §2 over all allowed short indices before taking the square root. Allow absolute labels through five. In a remaining block with both u,v even the fibre mass is at least 0.01230. Otherwise zero is a conservative lower bound on the fibre contribution. Add the short squared momenta to get the lower bound m². For a wall take c=0 without imposing a bulk parity restriction. Allow twelve oscillator spacings with |n_t|≤37. The padding is only an overestimate in the spectral sums.

Use the smaller of the inverse-eigenvalue heat integral bound and the counting bound divided by m². For padded squared radius L², evaluate the counting bound at heat time 1/(L²−m²). This gives exp(1)(1+X₀d)(1+Y₀d), with d=√((L²−m²)/(4π)). Maximum over parity classes gives M for the bulk gradient and T for differentiated wall modes. For the bulk trace on a wall at most six normal indices of one parity can occur, so replace the two-direction factor 2 by 3>√6.

In the connection estimate separate the scale factors K raised to powers p_i on the eleven orthonormal legs. Holding the other frame factors fixed, Cartan's torsion-free equation gives the following contribution to the connection one-form for i≠j,

    ω_ij = p_i (E_j log K) e^i − p_j (E_i log K) e^j.

Summing squares in the frame gives at most 2 Σ p_i² times the squared gradient of log K. Here Σ p_i²=5/9+6/36. Including the upper weighted frame factor, inverse K and small frame conversion gives a coefficient below 1.4. Keep the Koszul bound for the smooth part, increasing its cap to 0.8. Use the actual stationary derivative peak to check this cap and the enlarged smooth and wall field bounds. Hence Ω=1.4×0.033 M+0.8/3200 suffices. The displaced metric gauge condition still obeys the nondegeneracy check in Bounds.md §1.

Use the same three-by-three comparison for metric, form and wall. For an off-diagonal cost 2b|x y| use b(f x²+y²/f), with f=0.18 when y is the form slot and f=1 for the metric/wall pair. This is just a weighted row bound. At 0.183 its floor exceeds 0.0719. Multiplying by 2×0.99/8 gives a Hessian lower bound above 0.01779. The reversed independent warp coefficient exceeds 0.236. The complementary wall test of [wall_u.py](wall_u.py) uses the same fitted magnetic projection and integration by parts as before, with the actual even-index derivative cap and displacement. The net coefficient exceeds 0.078. This converts to a Hessian floor above 0.0386. The orthogonal wall generators have no linear force by the Cartan trace. The shifted electric dual contributes its positive square as in Bounds.md §7.

## 5. Lowest eigenvalue and scope of the result

The even sector of the coupled mean/profile system has curvature above 0.06. In the remaining odd sector write d for the β diagonal, j for an upper bound on the norm of its coupling to all H profiles, and C for a lower bound on their Hessian. [lowest_u.py](lowest_u.py) uses the homogeneous diagonal and the profile and mean displacement estimates of Bounds.md §8 to enclose d. Use pure β as a trial vector for the upper bound. For the lower bound take the smaller eigenvalue of

    [ d_lower    −j ]
    [   −j        C ].

Since j<0.0000862 and C>0.199, at fixed background 0≤d−λ_min≤j²/(C−d_upper)<4.1×10⁻⁸. This also shows why the width of the final enclosure is mostly uncertainty in d. No small-mixing assumption enters.

For every symmetry-preserving smaller cutoff the largest space supplies the same inequalities. The source fit, mean chart and field units are fixed. Restriction to a subspace can only reduce the norm of a linear functional or of point evaluation. The restoring inequalities already hold on the whole common ball. Apply the signed-gradient argument again on each subspace, then the same β trial vector and comparison there. This proves the uniform interval without assuming monotonicity of constrained eigenvalues along moving backgrounds.

At 0.184 the squared amplitude estimate is 4.00820, above the cap of 4 used in the series. Even retaining the nominal geometry constants, the three-by-three row floor would convert to about 0.01595, below the Wilson curvature. These are losses of two sufficient estimates. The diagnostic is neither a stationary-point test at 0.184 nor a new physical threshold. It leaves open tighter estimates or a higher cutoff.
