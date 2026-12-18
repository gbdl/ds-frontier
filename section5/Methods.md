# How to check the energy comparison

[Wall propagators and short waves](Boundary.md) · [Construction of the flux sector](Sector.md)

[Worked 69 ppm estimate](Higher.md) · [EFT assumptions and estimates](Assumptions.md) · [Off-shell variations and sensitivity](Offshell.md)

[Classical derivations](Classical.md) · [Interaction estimates](Physical.md) · [Two-derivative profile calculation](independent/reader12/section.md)


Each calculation answers one of two questions. How far can the energy at the bottom of the valley differ from the leading formula? Is the well in that formula deep enough to survive the difference? We can answer both without knowing exactly where the fields settle.

[**Inputs and hand checks**](Inputs.md) · Every numerical input to the scripts is included. The calculation uses both classical operator bounds and EFT estimates. Follow the classical derivation from the action to the numerical bounds. The accompanying interaction estimates show where EFT judgment enters. See the input guide for the values, their uses, and three classical bounds you can check by hand. [Energy and derivative estimates (CSV)](EFT-inputs.csv).

See [the four labels](README.md#where-each-number-comes-from) for how to distinguish a computed bound, a model input, an EFT estimate and an allowance.

## 1. What is held fixed?

**In the paper.** §5.4, Eqs. [(5.32)](../.paper-cache/main.pdf#page=53 "eq:eftwarp") and [(5.34)](../.paper-cache/main.pdf#page=53 "eq:eftrelaxed"), defines the warp constraint and the relaxed energy. Appendix B, Eq. [(B.3)](../.paper-cache/main.pdf#page=88 "eq:warpgradquadratic") and the paragraphs after it, explains the sign of the warp response. Appendix C, Eq. [(C.2a)](../.paper-cache/main.pdf#page=90 "eq:eftwarpcomparison"), gives the two energy comparisons.

Fix φ, the seven log lengths, three shears and the wall Wilson amplitude b, with compact flat variables allowed as in §5. The integers specifying the flux sector stay fixed. See the [simultaneous construction of the displayed tuple](Exact.md). χ denotes departures of the internal field profiles from the matched fields of §3. They already include the OM5 field K∗. The variable p measures a further change in the external warp. Denote the energy before eliminating p by F. At fixed χ its stationary value in p is locally a maximum. The effective potential is this stationary value, and the profiles minimize it locally.

```
F(φ,χ,0) ≤ V_eff(φ,χ) = F(φ,χ,p*(φ,χ))
V_rel(φ) = min over nearby χ of V_eff(φ,χ) ≤ V_eff(φ,0)
```

For a lower bound we can hold p at zero and bound the drop due to χ. For an upper bound hold χ at zero and bound the rise due to p. The code implements these two comparisons. It does not solve for a separate warp profile for every possible displacement.

**Units.** At fixed φ the common factor converting to the four-dimensional Einstein frame cancels in energy ratios. D is the positive magnitude of the leading Casimir term before that conversion. One ppm is 10⁻⁶ D(φ). A unit displacement has reference cost C_ref = 10⁻⁶ D. A quadratic coefficient is **half** a Hessian. A slope is the coefficient of the linear term at the starting point. The estimate of how much the energy can change is independent of an overall rescaling of the displacement unit.

## 2. How deep is the homogeneous well?

**In the paper.** §5.3, Eq. [(5.31)](../.paper-cache/main.pdf#page=51 "eq:eftwelltest") and Fig. 4, gives the two tests for the well. Fig. 3 in §5.2 shows what the valley floor represents.

**Reserved as an allowance** · We test shifts of up to 405 ppm at each geometry. We check below that it is small enough to preserve the well. At the end of part 8 we check that our estimate of the actual corrections fits inside it.

**Calculated here** · In `check_minimum.py`, `tree` evaluates the six positive terms of §4 and `casimir` the positive winding sum that is subtracted. Lengths are in eleven-dimensional Planck units. The order is X, Y, U, V, F, W, Z, followed by the three orthonormal shears and b. Some scripts call b “beta”. The numerical example has n₁ = n₂ = 2/3 and effective g = 79966. The stationary point uses a long winding list. The Hessian here is only for the eleven homogeneous variables.

For the region-wide test, `reference_basis` in `check_finite_well.py` fixes axes once using a nearby reference Hessian with n₁ = 0 and effective g = 79968. This is a coordinate choice. For the upper trial maximize over both endpoints of each flux range. See [section 4 of the sector derivation](Sector.md). In the lower energy estimate we drop the nonnegative first flux square and use 79964 in the third square, checking its sign first. Both changes lower the expression we test. No physical flux is varied to obtain a lower-energy competitor. The soft interval is [−0.13, 0.18]. The other nine metric coordinates lie in a ball of radius 0.050. The comparison of b = ±0.35 with zero is at every allowed metric.

The 79 centers cover the soft interval. At each center, directional derivatives through fourth order give the Taylor tensors by polarization. The script bounds their contractions on the transverse ball and the higher Taylor terms by positive series. The omitted winding sum is bounded by a lattice count. “Divided units” means division by the positive reference Casimir scale times the relative Einstein factor and the relative product aℓ of curvature and flux scales. In the boundary comparison the trial energy is subtracted **before** dividing. Only the signs matter. For the b boundaries the code prints the cost in local ppm directly. It exceeds 924, compared with 2 × 405 for the two energies moving in opposite directions.

### Vacuum energy and Hubble scale at the corrected minimum

Run `python check_finite_well.py` from this folder. The last lines give the ranges in §5.5. The same calculation runs as part of `python run_checks.py`. The separate 405 ppm test above establishes that the minimum stays inside the region. Here we use the smaller estimate of 279 ppm from Table 3 to bound its energy. Both conclusions depend on the EFT assumptions in §5.5.

**Allowing the minimum to move.** Write $C$ for the closed region in §5.3, including the compact angles, and $t$ for the central trial point. At fixed mean fields $\phi$, let $\mathcal V_{\rm rel}$ be the energy divided by $M_4^2$ after the profiles relax. With $\eta=279\times10^{-6}$ the estimate in Eq. [(5.44)](../.paper-cache/main.pdf#page=63 "eq-satisfies-bound") gives

$$
\mathcal V_0(\phi)-\eta\mathcal D(\phi)
\ \lesssim\ \mathcal V_{\rm rel}(\phi)
\ \lesssim\ \mathcal V_0(\phi)+\eta\mathcal D(\phi).
$$

Here $\mathcal D$ is the magnitude of the leading Casimir contribution in the same Einstein frame. Both $\mathcal D$ and the correction can vary across the well. Wherever the corrected minimum lies, its energy must exceed a lower bound valid everywhere in $C$. Conversely it can be no higher than the relaxed energy at $t$. Hence

$$
\min_{\phi\in C}\big[\mathcal V_0(\phi)-\eta\mathcal D(\phi)\big]
\ \lesssim\ \frac{V_{\min}}{M_4^2}
\ \lesssim\ \mathcal V_0(t)+\eta\mathcal D(t).
$$

At the §4 minimum, $\mathcal V_0/\mathcal D\simeq0.001009$, so the allowance there is about 28 percent of the net energy. Applying that percentage at the original minimum alone would miss its possible displacement.

**Units.** In units with $\ell_{11}=1$, the code chooses the seven lengths `L_REF` at $t$ to define the fixed reference volume. Thus $\sigma(t)=0$. Using the quotient volume and $2\kappa_{11}^2=(2\pi)^8$ gives

$$
M_4^2=\frac{\prod_i L_i^0}{8(2\pi)^8},\qquad
u=\frac{D_\star}{M_4^2}\simeq 6.97111\times10^{-32}.
$$

Here $D_\star$ is `D_REF` in `check_minimum.py`. Multiply an energy in units of $M_4^2D_\star$ by $u$ to get $V/M_4^4$. Choosing the §4 minimum as reference instead rescales the Einstein metric by a constant and gives the same dimensionless ratio.

**Upper bound.** At $t$ use `L_REF`, `SHEARS`, $b=0$ and the paper's fluxes $n_1=n_2=2/3$, $g_{\rm eff}=79966$. In the code's units let $T$ be the sum of the six classical terms and $D_{\rm kept}$ the magnitude of the retained winding sum. The omitted terms in the magnitude are positive. Dropping them raises the upper estimate because $1-\eta>0$. The result is

$$
u\,[T-(1-\eta)D_{\rm kept}]\simeq 8.96414\times10^{-35}.
$$

**Lower bound.** Now subtract $1+\eta$ times the Casimir magnitude, including an upper estimate for the omitted windings. As in the existence test, we drop a nonnegative flux square and lower the effective flux in the last square to 79964. The sign check above makes this conservative. Moving away from $b=0$ increases the wall energy and the last flux square. The leading potential and the local Casimir allowance are independent of the remaining periodic angles. The resulting lower estimate therefore applies for all of them, even when a correction depends on an angle.

The function `vacuum_bounds` calls `axis_check` on all 79 cells. To test a proposed lower limit $v=4.2\times10^{-35}$, subtract the constant $v/u$ in fixed energy units. Only then divide by the positive, position-dependent factor

$$
f(\phi)=e^{-\sigma}\frac{a\ell_B}{(a\ell_B)_t}.
$$

This division simplifies the Taylor estimates. For each cell, `lower_bounds` includes the full transverse ball, the interval along the soft axis, the fourth-order expansion and its remainder, and the winding tail. The smallest lower bound on the divided difference is positive (about $7.19\times10^{-5}$). Testing only the faces of the cylinder would be insufficient here.

The code also computes a lower limit without supplying $v$. In each cell it takes the positive lower bound on the divided energy before subtracting a constant and multiplies it by $u$ and the minimum of $f$ across that cell. The logarithm of $f$ is linear in the log lengths. If its slopes in cylinder coordinates are $s_0$ along the axis and $s_\perp$ transverse to it, its minimum log value in a cell centered at $c$ is $c s_0-0.002|s_0|-0.050\|s_\perp\|$. Taking the smallest of the resulting energy bounds gives about $4.20054\times10^{-35}$.

**Final ranges.** Rounding outwards gives

$$
4.2\times10^{-35}\lesssim V_{\min}/M_4^4\lesssim9\times10^{-35}.
$$

Taking the positive square root of each endpoint divided by three and again rounding outwards gives

$$
3.7\times10^{-18}\lesssim H_4/M_4\lesssim5.5\times10^{-18}.
$$

These are conservative limits under the stated matching and power counting assumptions. They allow for either sign of the net correction and give no probability distribution for it. The code bounds the analytic remainders described above and evaluates the inequalities in floating point. Machine roundoff has no separate interval bound.

### Other estimates in the well

**Useful ratios for the force estimates.** In `check_geometry.py` we divide the soft interval into 80 slabs. For any linear expression in the ten metric coordinates its range in a slab follows from its two axis values plus or minus 0.050 times the norm of its transverse gradient. We use this on log products of lengths. The numerator and D of a ratio often vary together. We keep the linear slope of log D before bounding the remainder. For a winding, the squared length without shear is a sum of exponentials. The log of a normalized sum of exponentials lies between the weighted mean exponent and that mean plus one eighth of the squared range. Apply this twice, to the squared lengths and to their inverse powers. A variance estimate tightens the second upper bound. A shear of size d changes log length by at most asinh(|d|/2). Separately, we bound the weighted Casimir response by testing both signs of the polynomial in §5.5, with the tail included. Each test covers the full ball in each slab.

## 3. How accurate is the starting energy?

**In the paper.** §5.4, Eq. [(5.36)](../.paper-cache/main.pdf#page=54 "eq:eftprofilebounds"), bounds the profiles. §5.5 explains the first row of Table 3 in the two paragraphs on the starting energy and the OM5 matching radius.

Write e∗ = P∗ − K∗P₀. P is the combination of flux with one wrapped index and dual circle curvature in §3. P₀ is its mean. The transverse square vanishes exactly because Y₄ = −⋆dK∗. The mean wrapped square is already in the leading potential. What remains is ⟨|e∗|²/(4K∗)⟩.

**Calculated here** · `check_warp_overlap.py` and `check_flux_square.py` use the Fourier solution of the periodic Poisson equation. They separate the long x profile, its high harmonics and the modes with other momenta. Multiplying the Poisson equation by h and integrating by parts gives an equality. Replacing a weighted integral by the largest value of its integrand gives a bound. Parseval and the momentum gap then bound the rms of the missing modes. The correction to K from adjusting the flux and circle connection follows from the Bianchi identity.

On the wall let H be the average of K∗ at fixed x, and M its average over the whole wall. The fit F* = F₀ H/M preserves the period. The wall remainder divided by the homogeneous wall energy is

```
⟨H²/K∗⟩/M² − 1 = (1/M − 1) + ⟨(H − K∗)²/K∗⟩/M² .
```

**Calculated here** · `check_classical_remainder.py` bounds the two pieces separately. In local ppm the bulk costs at most 0.003416 and the wall 0.001811. `check_source_profiles.py` changes the radial regulator at fixed monopole. It compares both refitted fields and a fixed trial flux and circle connection, updating K and Y₄. The latter comparison bounds a **difference** directly. Uniform density is a regulator. Neither calculation needs a microscopic core profile.

**Reserved as an allowance** · Table 3 keeps 0.30 ppm for this row. Compare the sum below 0.00523 ppm at radius 16 with the upper bound of 0.06215 ppm for the tested class with radii 7–16. Even the latter fits inside 0.30.

## 4. How can one bound a force and a Hessian for the same wave?

**In the paper.** §5.4 introduces the force and the quadratic cost. In Appendix C, start with the toy action, Eqs. [(C.1a)](../.paper-cache/main.pdf#page=89 "eq:efttoyenergy")–[(C.1e)](../.paper-cache/main.pdf#page=89 "eq:efttoydrop"), then follow the bulk expansion and slope bounds, Eqs. [(C.2b)](../.paper-cache/main.pdf#page=90 "eq:eftactualbulkslope")–[(C.7)](../.paper-cache/main.pdf#page=93 "eq:eftclassicalforcesparts"). For the wall and warp slopes see “Bounding the warp response and the motion of the wall fields.”

**Calculated here** · Begin with `check_toy.py`. For two Fourier amplitudes it computes the exact drop ½ JᵀH⁻¹J, then bounds that drop by the square of the dual norm of J divided by four times the least quadratic cost. Multiplying C_ref by 100 leaves the bound unchanged.

**Model input or derived bound** · For the classical bulk, use rms norms in the reference metric. Let U measure the gradients of the two log metric blocks together. Let R, T and Z₂ measure changes in the mismatch, the transverse square argument and the two-leg flux. The vector (U/√2, R/2, T/2, Z₂/2) has squared length C_ref. S measures the one-leg flux and the gradient of the fibre connection together. j measures ∇δK. Although the individual flux and curvature can nearly cancel in R, they cannot vary independently at fixed periods. Project the linearized Bianchi identity on the exact and coexact parts of the forms. Inverting a derivative on a mean-zero component costs at most 1/k, with k = 2π/X. This gives the input inequalities

```
S ≤ R + 0.3062 U + 0.00255 j + 0.1473 Z₂
j ≤ T + 0.1473 S + 0.078 U .
```

The frame action costs at most 1.47 times the metric amplitude. The twist and background flux each cost about 0.1041 k including the fitted fields. Thus 1.47 × 2 × 0.1041 < 0.3062. The coefficient on j comes from |P₀|/k. The coexact flux bound contributes √2 × 0.10412 < 0.1473. The change of Hodge star acting on dK∗ costs twice the 0.039 overlap in §5.4. `bianchi_rows` solves this pair and takes Euclidean row norms. This gives S < 2.070 √C_ref and j < 2.033 √C_ref.

**Why solve the two inequalities together?** One of the positive squares can be small even though the flux and the curvature in it are both large. Solving the Bianchi estimates for S and j controls those individual variations. For example substituting the second inequality into the first gives

```
(1 − 0.00255 × 0.1473) S ≤ R + (0.3062 + 0.00255 × 0.078) U
                               + 0.00255 T + 0.1473 Z₂ .
```

**Calculated here** · The coefficient on the left is positive. Divide by it, write the right side as a row acting on the four normalized sizes above, and use Cauchy–Schwarz. This is the first row of the inverse used in the code. The dimensionless coefficients in the two input inequalities must bound the indicated operators on the fields. Matrix inversion verifies the consequence of those bounds.

**The initial slope.** In `check_classical_forces.py` the factor involving the starting fields is ||e∗/K∗||. The factor involving the unknown direction is ||δe||/2 ≤ √C_ref. Their product bounds the first slope in [(C.3)](../.paper-cache/main.pdf#page=90 "eq:eftclassicalslopesplit"). The Poisson solve, the peak coframe change and the improved rms mismatch are computed. The script tests each contraction before using a rounded upper estimate. The other inputs are as follows.

**Model input or derived bound** · Part 2 supplies the energy ratios and part 3 the Poisson bounds. The coefficients below are analytic bounds on a general variation. The slope calculation takes these coefficients as given and checks the contractions with the matched fields.

| Effect | Input and its role |
| --- | --- |
| Overlap with wall stress | At fixed x, sum inverse normal momenta squared before taking the rms. For a general bulk wave of zero mean, its wall rms costs at most 1.002/k times its gradient rms. The wall mean costs only 0.00030/k since it selects zero tangential momentum. Use 0.0046 for the rms of the varying stress weight. |
| Varying the Einstein normalization | Differentiate the inverse square of the warped volume. The mean-zero variation pairs only with K∗ − 1. |
| Varying the wall connection | Use 1.006 and 1.105 times its covariant gradient norm for the normalized anti-self-dual and full linear field strengths. Extend the variation of the wall CS form linearly in the normal direction. Its flux norm costs 0.00354, and its mean projection costs at most 0.010 of that after fitting. These are operator estimates. |

**Calculated here** · The rounded bulk contributions are 0.066 + 0.050 + 0.020 + 0.021 = 0.157. For p they give 0.036. These are independent components of a slope vector, so take their Euclidean norm. The two wall contributions act on the same variable and add. This gives the conservative 0.20 and 0.07 used later.

## 5. Why should the stiffness remain positive as the fields move?

**In the paper.** Appendix C, “Bounding the classical bulk Hessian” and “The two bounds together,” Eqs. [(C.8)](../.paper-cache/main.pdf#page=93 "eq:eftreferencebulksquare")–[(C.10)](../.paper-cache/main.pdf#page=94 "eq:eftclassicalbulkchange"). For the opposite sign of the warp Hessian see Appendix B, Eq. [(B.3)](../.paper-cache/main.pdf#page=88 "eq:warpgradquadratic").

A positive Hessian at the starting point alone would not suffice. The whole displacement must have a restoring force strong enough to outweigh the initial slope. The calculation uses the same reference cost along the displacement.

| Reduction of the classical bulk coefficient | **Calculated here** at radius 16 | Used in the paper |
| --- | --- | --- |
| Varying weights and mismatch | < 0.01283 | 0.014 |
| Second-order term in P | < 0.01546 | 0.0175 |
| Change of the coefficient as the fields move | < 0.02525 from the stated bounding function | 0.0285 |
| Wall stress and Einstein normalization | **Reserved as an allowance** | 0.004 |

**At the starting fields.** In `check_stiffness.py` the weight is bounded below by min(1, min K∗, 1/max K∗²). The mismatch changes one slot of the reference vector by at most max|e∗| × ||δK|| / (2 min K∗). Apply the reverse triangle inequality to the entire vector before squaring. Next let P₂ = δ²P/2. The form action and the moving circle frame give

```
k ||P₂||₁ ≤ 1.47 √2 U S + 1.47² U² (0.0027)/2 + √2 S Z₂ .
```

These three terms cover varying the frame on varying flux, varying it twice on the background mismatch, and changing the circle connection on a two-leg flux. Pair this estimate with max|P∗/K∗|/2. The number 0.0027 covers the mean residual in gap units including the fit. For the small-term reserve compare 30 × 0.000884² for wall stress and 10D/k² for the volume normalization. The reserve is deliberately larger. On the wall, the twist acts as a shear of size ≤ 0.102 in the magnetic square. We take its least singular value squared, allow for the K weight and subtract the possible cost of the second-order CS lift (k times its mean absolute size ≤ 2.22 in wall-step units).

**Along the displacement.** The function `envelope` in `check_motion.py` is a reproducible version of the analytic estimate at radius 16. Its five terms correspond to metric gradients, transverse and wrapped squares, flux with two wrapped legs and wall magnetism. The last line includes the inverse square of the varying Einstein normalization. The variables used for differentiation distinguish all four physical slots, the warp gradient and the wall gradient. In units of √D the maximum widths by the triangle inequality are (6.70 + 7.00)/1000 = 0.01370 and (1.60 + 0.85)/1000 = 0.00245. We repeat the calculation with enlarged widths 0.021 and 0.00305.

For example, if B bounds the amplitude of a log metric perturbation, exp(2B) bounds the metric weight. The series exp(2B) − 1 − 2B starts at second order. Positive series of this kind dominate the change of the Hessian coefficient by coefficient, up to the chosen widths. The scripts differentiate the bounding function. They do not numerically establish that each operator is bounded by it. The principal analytic inputs are

**Model input or derived bound** · The next three estimates specify the inputs to `check_motion.py`. Part 2 bounds √D and k. Parts 3–4 bound the mismatch and the linear flux response. The peak and nonlinear product coefficients are analytic estimates supplied to the function.

- Fourier peak ≤ 2.17 × 10⁶ times rms gradient for fields through momentum 0.36, from Cauchy–Schwarz with a sum of inverse squared nonzero momenta. Use √D ≤ 6.325 × 10⁻⁹ and k ≥ 3.18 × 10⁻⁶.
- The wall-induced flux norm in √D units is bounded by 0.00354 r + 0.174 r² + 0.072 r³ with r in the same units. These powers follow from the linear, quadratic and cubic terms in CS transgression. A peak times an rms controls products. The commutator in the field strength costs 0.242 r² using the fourth norm of the connection.
- In the estimates for the wrapped square, 1.47 is the frame action, 0.1045 covers the background twist and large flux in gap units, and 0.000069 bounds the rms mismatch in √D units.

**Calculated here** · The code extracts second Taylor coefficients on a small complex circle and repeats with half the radius. It recovers mixed derivatives by polarization, subtracts the initial quadratic form and takes the operator norm on the physical slots. This retains the fact that a unit variation cannot have unit size in all four slots. The comparison gives 1 − 0.014 − 0.0175 − 0.0285 − 0.004 = **0.936**. The warp has the opposite sign. Its leading magnitude 1.5 allows 0.010 at the matched fields and 0.0041 for motion, so we use 1.484. The wall allows 0.0441 for motion against 0.892, so we use 0.847.

The radius test in the package checks the starting energy separately. The Hessian test uses the radius-16 estimates. It does not recompute the full Hessian bound for a continuous family of matching radii.

## 6. Where does EFT judgment enter?

**In the paper.** §5.5, Table 3, estimates changes in the energy. Appendix C, “Corrections to the slopes and stiffnesses,” Table 4, estimates their first and second variations. Eq. [(C.13)](../.paper-cache/main.pdf#page=97 "eq:omtidalresponse") illustrates the OM5 response.

**Estimated by EFT** · For unknown higher-dimension terms we assume ordinary dimensionless couplings and use UV scales of 0.50/ℓ₁₁ on the wall and 0.75/ℓ₁₁ in the bulk. Lowering the scale enlarges a correction proportional to a positive power of momentum divided by that scale. This choice alone cannot fix the energy, slope or stiffness of a whole class of interactions.

The classical bounds above use analytic norm estimates. For loops and short-distance source interactions we also need **physical estimates**. The independent inputs are visible in `force_and_stiffness_inputs.py`. Each row of ROWS gives an energy size, four slopes and three long-wave quadratic losses. LONG_SHORT gives the corresponding losses in couplings between long and short waves. Rows are allocations within a combined estimate. An energy estimate alone does not bound either of its derivatives.

| Interaction | How its size is assessed | Scope of numerical check |
| --- | --- | --- |
| **Estimated by EFT** · Local HW, 25 ppm | The exterior curvature and flux are weak. Subtract the shift of interval length, then use the matched cubic reflection phase πp³/4 and vanishing fifth-order coefficient. Higher powers are estimated at a wall scale 0.5 in Planck units. Sum normal waves coherently at the wall. | **Model input or derived bound** · The matched phase is an analytic input. **Calculated here** · `check_sources.py` gives 6.39 ppm per leading invariant. Even adding the magnitudes for the metric and the form gives less than 13 ppm. We allow 25 for the combined terms. |
| **Estimated by EFT** · Local OM5, 4 ppm | Subtract the isolated supersymmetric field before estimating response to incident fields. No new localized light mode. A background tide suppresses energy and slope, but each variation can itself produce a tide. | The 4 ppm applies to the weak tide after subtracting the much larger self-field. Its size is a matching judgment. The quadratic example below uses a computed mode count. The energy and microscopic couplings are estimates. |
| **Estimated by EFT** · Bulk one loop, 90 ppm | About 19 for path lengths, 20 for spin and source terms, 49 for reflection and wall interactions. | **Calculated here** · `check_loop_ingredients.py` gives the signed leading change from the x profile (−4.47 ppm at the fit). The uniform second-order bound is below 11 ppm. The other terms use EFT estimates. |
| **Estimated by EFT** · Wall one loop, 23 ppm | Sum polarizations before taking absolute values. Periodic transport cancels through cubic order. Include the other images, local couplings, mixed propagation and uncertainty. | **Calculated here** · `check_loop_ingredients.py` and `wall_recipe.py` test polarization traces and integrate the leading heat-kernel upper estimates. About 8.12 ppm comes from this integral with allowance for displaced profiles. |
| **Estimated by EFT** · Higher loops, 69 ppm | Diagrams with wall lines cost about 35, including about 21 from separated vertices and 9 from short separations. Pure bulk diagrams cost about 34. Subsequent derivatives and loops are suppressed by powers of momentum relative to the matching scale unless a short-distance subdiagram renormalizes a local coupling. | The 35 and 34 add without cancellation. The [worked estimate](Higher.md) integrates the two-loop power estimates. The series is treated as an EFT expansion. |
| **Estimated by EFT** · Local operators and thresholds, 11 ppm | Short-distance pieces without winding after matching, including massive thresholds. Use ordinary coefficients with scales 0.50 on the wall and 0.75 in the bulk. | The lower UV scales weaken the suppression. The 11 ppm remains an estimate on the combined terms. |
| **Estimated by EFT** · Very low 4d momenta, 7 ppm | Count the remaining long proper-time part of both loops after the profiles have relaxed. Use derivatives of these terms when testing stiffness. | We keep both tails and use their adverse derivatives as well. `check_loop_ingredients.py` evaluates a wall infrared example. The combined row is an estimate. |
| **Reserved as an allowance** · Normalization and other, 1 ppm | Residual Einstein normalization and smaller effects. | Reserve. |

**Calculated here** · `force_and_stiffness_inputs.py` sums the eight rows to 230 ppm. Of this, 7 ppm belongs to the relaxed configuration. The other 223 ppm and the 0.30 ppm classical allowance from part 3 give 223.30 ppm on the starting fields.

**How the higher-loop row is assembled.** The following power estimates group diagrams by the fields that propagate. In each ordered pair the first number is for a bulk variation, the second for a wall variation. In each triple the last entry bounds mixing.

| EFT estimate | Energy (ppm) | Long slopes | Short slopes | Long stiffness losses | Long–short losses |
| --- | ---: | --- | --- | --- | --- |
| Diagrams with wall lines | 35 | (0.62, 0.47) | (0.59, 0.15) | (0.018, 0.026, 0.019) | (0.021, 0.016, 0.019) |
| Bulk lines only | 34 | (0.53, 0.021) | (0.18, 0.013) | (0.008, 0.002, 0.003) | (0.005, 0.001, 0.002) |

When vertices approach each other the short part renormalizes a local interaction. Its derivatives can act on the incident wave, even when the energy on the starting fields is tiny. For example a six-power suppression at typical loop momentum 0.10 and wall scale 0.50 gives (0.10/0.50)⁶ = 0.000064. At a resolved momentum of 0.36 the same ratio to the sixth power is about 0.14. This explains why the derivative estimates have their own allowances. The entries are collective estimates rounded at the accuracy of the EFT calculation. For example 0.47 + 0.021 gives 0.491, quoted as 0.49, and 0.15 + 0.013 gives 0.163, quoted as 0.16. They are not separately rigorous bounds on diagram classes. `force_and_stiffness_inputs.py` checks the rounded combination. Retaining both larger wall slopes gives the same 279 ppm total. Run `python check_relaxation.py --unrounded-wall` to check.

**Estimated by EFT** · **An example of the UV scale.** In `check_sources.py` the wall reflection phase can contain a term h₇p⁷. Taking h₇ = (0.50/ℓ₁₁)⁻⁷ makes this term 128 times as large as setting h₇ = ℓ₁₁⁷. We also add the magnitudes of the two leading terms even though they can cancel.

**Calculated here** · At momentum 0.12/ℓ₁₁ the resulting example gives a loss of 0.01488 in stiffness. Table 4 allows 0.035. The script takes the curvature bound 1.5 × 10⁻¹⁰ in Planck units and the matched cubic coefficient π/4 as given. The calculation covers the leading terms of this row.

**Calculated here** · **Wall integral.** Use `python wall_recipe.py --details` to inspect each interval. The variable t is proper time in squared Planck lengths. Sum shifted Gaussians over the wrapped torus, grouping the s windings modulo six because of the 5/6 tilt. Treat translations and rotated images separately. The Gaussian has denominator 4.6t to allow for path distortion. The factor 248 counts gauge generators. In the translation sector common transport starts at fourth order, while the additional scalar insertion can contribute at lower order. Differentiating the length and transport estimates gives bulk and wall probes. The average and peak background sizes and derivative factors in `at` are analytic inputs. Seven or 23 normal harmonics can add coherently, hence √7 and √23 on normalized amplitudes. Integrate on log t to 2.35 × 10⁶. The short-distance zero image is excluded below 10⁴. The program prints results with and without the profile corrections, in the order energy, bulk slope, wall slope, bulk loss, wall loss, mixed loss. Only the larger estimate is used in the comparison. The long-time part is separate.

**Local wall example.** The first lines of `check_sources.py` estimate two interactions of the wall with the bulk metric and form. The curvature and the gradient of the normal flux both involve second derivatives of K at the wall. For each, the leading energy estimate divided by D is (4/Z)(π/4) T₂²/(4D) with T₂ the wall rms of these derivatives. Use 1.5 × 10⁻¹⁰ for T₂ from the damped tangential Fourier sum. We allow both magnitudes even when their leading parts cancel. Two field variations instead cost powers of the resolved momentum E. The cubic and seventh-order phase terms contribute in proportion to (π/4) E² + 0.50⁻⁷ E⁶. The code includes normal coherence and gradient conversion factors 6 and 4 for the metric and form. The allowance covers additional interactions beyond these principal terms.

**OM5 quadratic response.** In `check_sources.py` sum the short transverse momenta u,v,z for each parity class. The allowed x,y momenta lie in a disk. Bound their count by its area divided by the momentum cell area plus two line counts and an endpoint. This works for arbitrary shifts from the shears. Divide by the physical half-period cell volume to get the largest count density A₀. Cauchy–Schwarz then bounds the squared field sampled on the planes, averaged over the planes. At momentum E = 0.12 the code obtains A₀ < 3.12 × 10⁻⁸. The example loss in stiffness is

```
(q/2) A₀ × 5² × (10 f² + 24 E² t²),     q = (2π)³.
```

Here 5 converts the norm of the step to a field-gradient bound, 10 and 24 are illustrative ordinary local flux and curvature couplings, and f,t allow short-wave amplification of flux and tide. The extra E² comes from two more derivatives. Using (1,1) and then (4,9) gives 0.0010 and 0.0182, both covered by 0.026. The numerical count does not determine the sign or size of a microscopic coupling. In particular 4 ppm and 0.026 answer different questions.

## 7. What happens on allowing the fields to move?

**In the paper.** §5.5, “From the matched profiles to the valley floor at fixed φ.” Appendix C checks shorter waves in Eqs. [(C.15)](../.paper-cache/main.pdf#page=98 "eq:eftshortwavedisplacements")–[(C.18)](../.paper-cache/main.pdf#page=99 "eq:eftshortenergy"), then the longer waves, their displacements and the energy change in Eqs. [(C.19)](../.paper-cache/main.pdf#page=99 "eq:eftlongshort")–[(C.24)](../.paper-cache/main.pdf#page=101 "eq:eftlongenergy").

**Model input or derived bound** · Part 4 gives classical slopes of 0.20 and 0.07. Part 5 gives the bulk, warp and wall coefficients 0.936, 1.484 and 0.847 and mixing 0.014. Part 6 and `force_and_stiffness_inputs.py` supply the interaction estimates in Table 4.

For long waves the adverse changes to the quadratic coefficients are 0.133 in bulk and warp, 0.094 on the wall and 0.070 in their mixing. In the long-short couplings those numbers are 0.170, 0.057 and 0.071. In `check_motion.py` the matched long-short matrix is an analytic estimate of residual overlaps. Constant bulk terms are diagonal in momentum. The nonconstant coefficients, sources and wall terms mix bands. For example the transverse square contains the metric variation acting on dK∗. At separated momenta only the high harmonics of K∗ can bridge that separation. Add the possible change of the couplings as the fields move, and take Euclidean norms over bulk and warp. Use a fraction 0.37 of that change for the force averaged down the long ray with zero short displacement. This uses the smaller swept width and the average of each positive power along the ray. The first two source rows contribute another 0.054 + 0.020 to the corresponding bulk coupling, giving 0.100 + 0.074 = 0.174. On the wall side the slopes already cover the motion.

For the mixed coupling in the shorter-wave force the same addition gives 0.014 + 0.010 + 0.004 = 0.028. The other two averaged couplings, 0.0035 and 0.037, come from `check_motion.py`. The wall force estimates already cover changes over the displacement range.

**Model input or derived bound** · For the shorter waves Appendix C, “How much can the shorter waves readjust?”, supplies the leading restoring coefficients 0.90 (bulk) and 0.845 (wall) and the coupled scale 0.83. `check_relaxation.py` uses these analytic estimates. The displacement limits in part 5 are chosen test ranges. We verify that the forces point back inside them.

**Estimated by EFT** · `check_relaxation.py` uses the two different estimates of omitted interactions in Appendix C. The factor 1.34 enlarges the calculated short displacements under the specified forces. The factor 1.80 enlarges the effective inverse stiffness 1/0.83 used for the energy and for inverse pairings between the specified couplings. Both increases weaken the test. They allow, for example, repeated wall scattering and the tidal response of a plane. Their precise sizes are power-counting judgments. We use the 1.34 cap uniformly through turn-on of the specified force at any fixed long profile in its box. The uniform signed floor in part 8.2 gives invertibility. With smooth matching, a short solution continued from zero stays away from the boundary by the displacement estimates. We use the inverse pairing bound on the relevant force and coupling directions along this continuation as well. Neither estimate specifies the response to an arbitrary new force.

**Calculated here** · Elimination of a short amplitude $s_{\rm short}$ with quadratic cost $Q s_{\rm short}^2$ and coupling $2a s\,s_{\rm short}$ reduces the long stiffness by a²/Q. Apply that rule to mixtures, taking the worst signs. The smaller eigenvalue before rounding the matrix entries is 0.473216 to six decimal places. For Eq. [(C.21)](../.paper-cache/main.pdf#page=100 "eq:eftreducedpositive"), round the diagonal entries down to 0.6082 and 0.7076 and the mixing magnitude up to 0.1780. This gives 0.473092 to six decimal places. This 0.47 bound applies to original long profiles after relaxation. Part 8.3 uses an independent joint bound. Separately check that the maximum force points inward at each displacement limit, reversing the warp equation.

**Calculated here** · Then use the two comparisons in part 1. The short adjustment costs at most 19.76 ppm. With those waves stationary the long adjustment ranges from −26.46 to +15.20 ppm. Use **one** allowance of 27. The remaining question is whether waves with momentum on the wrapped torus or additional wall charge can lower the energy further. Part 8 answers this and then sums Table 3.

## 8. Do other modes have restoring forces and positive kinetic energy?

**In the paper.** §5.5 asks how much the fields can lower the energy by readjusting together. In Appendix C, begin at “Extending the stability test.”

At each choice of the mean fields φ (radii, shears and homogeneous gauge variables), we have already found a nearby stationary configuration allowing an initial set of profiles to vary. We solved the warp constraint as part of that calculation. We now enlarge the set. The original profiles and the warp may readjust too.

**Two questions complete this step of the stability argument.**

1. **Is there a restoring force in every added direction, including mixtures with the original sector?** **Calculated here** · Part 8.3 retains at least **0.030** per squared displacement of all the neutral waves, including the short ones. The charged modes pass a separate test.
2. **How much does the energy change?** Even a stiff mode moves if there is a force on it. Here the forces on the extra modes are very small. We find a nearby solution and bound the energy change by **less than 0.001 ppm** of the local Casimir magnitude. **Reserved as an allowance** · Table 3 sets aside **1.50 ppm** for this step.

There is no special calculation whose answer is exactly 1.50. It is a conservative choice of how much room to leave in the energy comparison. We show why it suffices. The energy already assigned to loops on the starting fields stays in the other rows of Table 3.

**How to read part 8.** Follow 8.1–8.4 in order, then continue to the charged wall field and the kinetic energy. Open notes A–E beside the relevant steps if you want to check an input. You can leave them closed on a first reading.

**What the numbers mean.** A calculation evaluates a formula on the fields or a bound over the trial region. A classical operator estimate bounds the action of the background on a general wave. An EFT estimate assigns a size to an interaction after matching. The stiffness estimates must hold throughout the tested displacements at every allowed φ.

Run `python run_checks.py modes` for the neutral and charged tests. Run `python check_extra_modes.py` for just the neutral comparison, the supporting calculations and the kinetic sign test. The offline reader includes the recorded run and Python source.

### 8.1  Which fields are we adding?

**In the paper.** §5.5 first restricts the profiles to waves independent of (t, s) and neutral under both generators. The first two paragraphs of “Extending the stability test” in Appendix C identify the fields to add.

Expanding an internal profile in waves gives amplitudes that are fields in four dimensions. The waves we started with are independent of the two wrapped coordinates t and s and neutral under both diagonal generators of the wall gauge group. In the magnetic SU(3) these generators are Vₘ = diag(1,1,−2)/3 and Hₘ = diag(1,−1,0). For a gauge matrix component in row i and column j the charge is the difference of the two diagonal entries.

| At fixed φ | Fields | What protects them? |
| --- | --- | --- |
| Original sector | The profiles just described, including the independent external warp in the constraint | Part 7 gives at least 0.47 per squared long displacement after short relaxation under the restricted pairing estimate. |
| Additional fields neutral under Vₘ | Metric, three-form and wall waves with momentum along t or s, and the wall components 12 and 21 | A momentum gap supplies stiffness. Local conservation of momentum and Hₘ charge suppresses the initial force. |
| Charged under Vₘ | Other components of the wall gauge field | Unbroken Vₘ charge forbids a linear term. We still check the sign of the quadratic energy. |

The 12 and 21 components have Hₘ charges ±2. We call this pair **root 12**. It will matter that the largest estimated force acts on this relatively stiff wall field. Short and long waves occur within these sectors. The split at internal momentum about 0.12/ℓ₁₁ is independent of the split by charge and fibre momentum.

**Why two tests?** A single wave carrying a conserved nonzero label cannot occur linearly in the potential. A wave and its conjugate have opposite labels and *can* occur together. So the smallness of the force gives little information about stiffness. We first test the quadratic energy.

### 8.2  Do the added fields have positive stiffness?

**In the paper.** Appendix C, Eq. [(C.21)](../.paper-cache/main.pdf#page=100 "eq:eftreducedpositive"), gives the original sector’s 0.47 bound. Here we derive the joint comparison in Eq. [(C.29)](../.paper-cache/main.pdf#page=103 "eq:eftextendedcost"). For the sign of the warp response see Appendix B, Eq. [(B.3)](../.paper-cache/main.pdf#page=88 "eq:warpgradquadratic"), and the comparison in Eq. [(C.2a)](../.paper-cache/main.pdf#page=90 "eq:eftwarpcomparison").

Use Q for the coefficient quadratic in the displacement, i.e. half the Hessian applied to the displacement twice. First keep the approximate conservation of fibre momentum and Hₘ charge. The original and additional fields then decouple. Consider the added neutral fields alone.

Let **m** and **r** be the sizes of a long bulk and wall wave. The squares of these sizes are the leading gradient and flux costs for the *same displacement* whose full cost we want to bound. Let **y = (m,r)** and let **z** denote the corresponding short-wave sizes. A matrix here compares entire sets of waves. Its entries are bounds on quadratic forms or couplings, rather than masses of individual particles.

**At fixed short waves.** In the order bulk, wall, use the following contributions. Each entry in the last column multiplies 2mr with the adverse sign.

| Contribution | Bulk m² | Wall r² | Magnitude of mixing |
| --- | ---: | ---: | ---: |
| **Model input or derived bound** · Two-derivative bulk and wall energy | 0.870 | 0.915 | 0.010 |
| **Estimated by EFT** · Allow for loops and local interactions away from the OM5 matching correction | −0.129 | −0.107 | 0.080 |
| **Estimated by EFT** · Allow for OM5 matching and tidal response | −0.088 | −0.007 | 0.021 |
| **Calculated here** · **Result** | **0.653** | **0.801** | **0.111** |

The resulting lower comparison is yᵀAy, with A₁₂ = A₂₁ = −0.111. For instance 0.653 = 0.870 − 0.129 − 0.088. Notes A and B give the classical field bounds. Note C explains the interaction estimates.

**Now let the short waves adjust.** A long displacement can drive shorter waves through a coupling between the two bands. Write R for upper bounds on those couplings. A row labels the long field and a column the short one. Use a common bound for both bulk–wall entries.

| Magnitude | Bulk–bulk | Wall–wall | Mixed |
| --- | ---: | ---: | ---: |
| **Model input or derived bound** · Two-derivative energy | 0.160 | 0.086 | 0.010 |
| **Estimated by EFT** · Further interactions | 0.188 | 0.084 | 0.088 |
| **Calculated here** · **R** | **0.348** | **0.170** | **0.098** |

**Estimated by EFT · Uniform short-wave costs.** We test both bands together. Write the short reference cost as u² + v² for the bulk and wall, respectively. Before the additional losses in 8.3, assume the following costs for **every** short packet, in the same norms throughout the well and the tested displacements.

| Sector | Short physical cost at least | Magnitude of pure short warp cost at least |
|---|---:|---:|
| Original | 0.28(u² + v²) | 0.28u² |
| Added | (0.765/1.82)u² + (0.890/1.64)v² | (0.765/1.82)u² |

Use the bulk norm of the warp wave in the last column. Require the warp cost to be negative. The short physical entries bound the entire quadratic form, including bulk–wall mixing. The original **0.28** is an additional quantitative hypothesis. The added physical and warp bounds are independent hypotheses on all allowed polarizations and their superpositions. Pairings of the inverse on the original drives and couplings do not establish them. The [short-packet calculation](Short-packets.md) explains why the modeled interactions in the original sector leave **0.487**. That comparison motivates the hypothesis without establishing it for every matched interaction.

**Calculated here · Keeping all the waves.** Put the four sizes in the order long bulk, long wall, short bulk, short wall. Apply the long entries and couplings of part 7 for the original sector, and the entries above for the added sector. The two lower comparisons are

```
Original                             Added
 .803  −.084  −.290   −.0754          .653  −.111  −.348  −.098
−.084   .753  −.0863  −.116          −.111   .801  −.098  −.170
−.290  −.0863  .28     0             −.348  −.098   b      0
−.0754 −.116   0       .28           −.098  −.170   0      w
                                     b = .765/1.82,  w = .890/1.64
```

They exceed **0.110** and **0.115** times the identity. For a hand check, subtract the claimed bound from each diagonal. In the resulting matrix subtract the two short columns' outer products (restricted to their first two entries and divided by their respective remaining diagonals) from the long two-by-two block. Its first diagonal and determinant are positive in both cases. Equivalently, apply each original matrix to a positive vector. For (7,4,14,6) and (105,47,135,43), respectively, each row gives more than the claimed bound times the entry of the vector in that row. Since all off-diagonals are nonpositive, scaling rows and columns by that vector makes the shifted matrices strictly diagonally dominant.

**Warp constraint.** Reverse the warp rows of the stationarity equations. In the symmetric quadratic form the physical–warp terms cancel. For the reversed warp the long and short diagonal pairs are (1.351,0.28) and (1.093,b), with mixing magnitudes 0.290 and 0.368. These clear the same floors. The physical Hessian gains a positive semidefinite term when the negative warp block is eliminated. The comparison with both signs retained also controls motion of the warp.

<details id="inputs-a">
<summary>A. Where do the classical entries 0.870 and 0.915 come from?</summary>

**In the paper.** Appendix C, “Extending the stability test,” introduces the joint estimate in Eq. [(C.29)](../.paper-cache/main.pdf#page=103 "eq:eftextendedcost"). This note works back to the classical bulk and wall costs entering that estimate.

**The momentum gap.** An internal gradient counts proper momentum. For a wave with labels (nₜ,nₛ) the two components on the wrapped torus, in the orthonormal frame of §4, are

```
2π nₜ/F,      2π [(nₛ + 5nₜ/6)/W − d nₜ/F].
```

F and W are lengths, d is the dimensionless shear of this frame. The labels are integers for ordinary bulk fields. Certain wall components allow nₛ in thirds. If nₜ = 0, use the smallest nonzero nₛ. For |nₜ| = 1 or 2 choose nₛ closest to −5nₜ/6. For |nₜ| ≥ 3 the first component alone suffices. The u identification gives root 12 a gap π/U. `gaps` in `extra_mode_inputs.py` bounds lengths and shear over the whole trial region using the two ends of the soft coordinate and the radius of the transverse ball. It finds gaps exceeding 0.011 for bulk and 0.00935 for these wall components, in inverse Planck lengths.

**Bulk.** Write h for a traceless metric variation in a transverse gauge, and δG for the corresponding independent variation of the four-form, postponing the flux induced by a wall variation. Here h is a tensor, distinct from the scalar Poisson profile in §3. If D₀ differentiates the components in the reference frame, the reference cost is

```
m² = ‖D₀h‖²/8 + ‖δG‖²/4 .
```

Use rms norms with the background volume weights. The covariant derivative ∇ also differentiates the frame. For ‖D₀h‖ = 1, let l and u bound the norm of the component derivative in the displaced frame from below and above. Let ω, v and g bound the norms of the spin connection times h, the covariant divergence of h and the background flux times h, respectively. Let ρ bound the tension density paired with |h|².

The Einstein term in exponential metric variables on this trace-free slice is

```
[‖∇h‖² − 2∫ Rᵢₖⱼₗ hⁱʲ hᵏˡ dμ − 2‖div h‖²] / 8 .
```

Here dμ is the normalized measure and the curvature is that of the displaced background. The difference between covariant and frame gradients costs at most √2 ω. In the curvature term write R as a derivative of the connection plus its square. Integrating the derivative by parts puts one derivative on a test wave. Antisymmetry and Cauchy–Schwarz bound the loss inside the brackets by 4ω(v + u/√2 + ω) + 4ω². The six longitudinal directions of the tension give a determinant variation. The squared trace on that block is bounded by (30/11)|h|², by projecting its identity matrix onto traceless eleven-dimensional matrices. With the tension normalization and determinant expansion the trace coefficient costs (30/11)/16 < 0.174. Allow 0.174 for the coefficient and 1.1 for the metric weights.

Thus in the two sizes ‖D₀h‖/√8 and ‖δG‖/2 the metric diagonal is bounded below by

```
(l − √2 ω)² − 4ω(v + u/√2 + ω) − 4ω² − 2v² − 8 × 0.174 × 1.1 × ρ .
```

In the local flux norm the flux diagonal is 1. Below we also check the common reference norm used for the momentum split. Changing the inverse metric acting on a four-form mixes h with δG. A traceless diagonal variation on four indices has norm at most √(4 − 4²/11) = √(28/11). With the gradient units above the adverse off-diagonal entry is −√(56/11) g. The pure metric term from varying this flux weight twice is nonnegative.

**Model input or derived bound** · The next table lists the analytic bounds used in `extra_mode_inputs.py`. Note B calculates the source overlaps. The frame, smooth flux and divergence estimates are checked in classical note 6 and check_frame_bounds.py.

| Classical multiplier estimates | l | u | ω | v | g | ρ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Long waves | 0.986 | 1.011 | 0.014 | 0.041 | 0.017 | 0.0017 |
| Either band | 0.978 | 1.011 | 0.021 | 0.060 | 0.024 | 0.0239 |

**Calculated here** · `bulk_cost` takes the smaller eigenvalue and gets **0.87217** and **0.77389**. This explains 0.870 in A and the conservative 0.765 in the short-wave inverse. The next note reproduces the source part of these multiplier bounds. The frame distortion, divergence, flux and smooth-profile estimates over the displacement range are analytic inputs. They allow for the change of metric and flux after the original profiles have relaxed.

**Model input or derived bound** · **Wall.** In the wall gradient norm the leading curl costs one. The internal twist, the change of the connection and the background magnetic field can reduce it. The bulk flux also responds to the wall connection through the Chern–Simons boundary condition. Use the same curl, spin and stress inequality as in `charged_floor` in `check_geometry.py`, now with the larger gap 0.00935. The function `wall_cost` spells out the losses in both signs. It uses 0.020 metric distortion, 0.0008 for the spin coupling, the wall gradient change 0.0021√D/√(π/Z), and smooth and rough stress bounds of 0.60 and 2.4 in millionths. These are estimates on the displaced fields.

One convenient refinement for reproducing the wall entry is to bound the inverse fourth-power sum on x,y by its zero mode, the two axis integrals and the plane integral. For kᵢ = 2π/Lᵢ and λ = 0.4 × 1.62 × 0.00935 this gives

```
Σ [λ² + (kₓnₓ)² + (kᵧnᵧ)²]⁻²
    ≤ λ⁻⁴ + π(kₓ⁻¹ + kᵧ⁻¹)/(2λ³) + π/(kₓkᵧλ²).
```

Apply the one-dimensional peak-plus-integral bound twice to the decreasing summand. This sum controls the fourth norm used in products of waves. The part varying also along u,v uses the same Sobolev estimate as `charged_floor`. With the above inputs the interval is [0.9392, 1.0617]. We keep **0.915** on long waves and **0.890** on short ones. For orthogonal bands the identity has zero cross term. Subtract the midpoint of the interval times the identity. The remaining operator norm is at most half the interval width, here below 0.062, sufficient for **0.086** in R.

**Checking the reference flux norm.** Long and short reference harmonics are orthogonal in the homogeneous norm. The displaced flux weight can couple them. For this check assume its spectrum relative to the reference weight stays in [0.96,1.12] over the displacements. Subtracting the midpoint 1.04 limits the direct flux cross term to 0.08. With the sharper frame estimates in `check_frame_bounds.py`, use 0.96 for the flux diagonal and multiply the metric–flux estimate by √1.12. The two bulk floors exceed 0.900 and 0.801, sufficient for 0.870 and 0.765. The metric cross term is below 0.131 and the metric–flux cross term below 0.041. The matrix with diagonal (0.131,0.080) and off-diagonal 0.041 has norm below 0.154, sufficient for 0.160. This is a consistency check conditional on the weight range and frame estimates. Use the same reference norm in the remaining interaction estimates.

**Other classical entries.** For bulk–wall mixing the bulk trace at the wall costs up to about 134 times the gradient norm, from √(0.011⁻² + 209/(2 × 0.011)). It couples to the small magnetic field, of size at most about 1.15 × 10⁻⁵. Including the bulk flux induced by the wall, whose first variation costs less than about 0.002 in wall units, the estimated mixed entry is **0.010**. The two band estimates for the independent warp use its negative gradient energy and allow for the background stress. We take **1.31** and **0.180** as conservative magnitude and mixing inputs.

</details>

<details id="inputs-b">
<summary>B. How can a localized source have a small overlap with a wave?</summary>

**In the paper.** §5.5, “Does the OM5 matching radius matter?” explains the regulator. Here we estimate an overlap needed for the stiffness in Eq. [(C.29)](../.paper-cache/main.pdf#page=103 "eq:eftextendedcost").

The plane's own monopole field is already matched. To estimate the remaining quadratic terms we need to know how large a *regular wave* can be near a plane for a given gradient cost. The integration radius is a regulator. No knowledge of the density inside the physical OM5 core is required.

**Calculated here** · For the bulk at fixed nonzero fibre momentum the transverse Green function has an effective mass of at least 0.011. For long waves an upper estimate of the number per unit volume that can add coherently at a source is A₀. Weighting each wave by inverse squared momentum gives A₂, the corresponding bound per unit gradient cost. `source_multipliers` uses the positive heat sum

```
h(t) = exp(−0.011² t) (4πt)⁻⁵ᐟ² ∏ᵢ Σₙ exp(−n² Lᵢ²/(16t)).
A₀ ≤ exp(a E²) h(a),      A₂ ≤ exp(b E²) ∫ᵦ^∞ h(t) dt.
```

The product runs over x,y,u,v,z. The image spacing is half a coordinate period. Translations of a Gaussian lattice sum are bounded by the unshifted sum. Use lower bounds on lengths. The inequalities follow mode by mode from 1 ≤ exp[a(E²−k²)] below the momentum cut E and ∫ᵦ^∞ exp(−k²t)dt = exp(−bk²)/k². Use E = 0.121 to cover the small shift of the band edge, a = 170, b = 95. The result is A₀ < 5.8 × 10⁻⁸ and A₂ < 6.5 × 10⁻⁶. In the covering-space source convention q = (2π)³, so qA₂ < **0.0017**.

For both bands use a ball of radius 7ℓ₁₁ in this overlap check. A bound on the convolution of a positive density with the massive Green function bounds the integral of the density against |h|² per unit gradient cost. This follows by applying the Schur test to the Green function with a square root of the density on each side. In five dimensions the kernel at distance r is (1+mr) exp(−mr)/(8π²r³) with m = 0.011. The same ball contributes at most the average of 1/(8π²r³) at its center. For a uniform regulator this is 5/(2 × 8π² × 7³). Indeed the radial average of r⁻³ over a ball of radius R is (5/R⁵) ∫₀ᴿ r dr = 5/(2R³). For the other balls the code sums a bound by distance, allowing the two endpoints to approach by 14. In the nearest six shells we sum the individual short-period spacings. We get 0.023074. The result, including q, is below **0.0239**.

`gradient_transfer` also checks the change of the source profile when transferring the regulator from 27 to 7. Its gradient vanishes outside 27 and its gradient is bounded by 3π min(r/7⁵, 1/r⁴) inside. This follows by Gauss' law, with the enclosed fraction (r/7)⁵ inside the smaller ball. Integrate the square of this bound against the massive kernel as above. The integrated squared-gradient envelope is at most (8π²/3)(3π)²(1/7 + 1/3)/7³, by integrating inside and outside radius 7. Its Newton potential at the center is at most 5π²/(4 × 7⁶). The code uses the massless radial shell theorem for each ball and bounds the exponential screening factor at the nearest point. **Model input or derived bound** · Adding 0.0016 for the smooth profile, 2.033 × 0.00044 for the original relaxation and 0.00034 for the metric correction gives gradient multipliers below 0.0082 and 0.0137. These last three inputs and the connection estimate 1.205 times the gradient multiplier plus 0.0035 use the matched-field estimates. For a conformally rescaled orthonormal frame the connection contains first derivatives of log K. The additive term covers the twist and the varying frame. The resulting bounds on ω are 0.014 and 0.021.

</details>

### 8.3  What if the original and added fields move together?

**In the paper.** Appendix C, Eq. [(C.29)](../.paper-cache/main.pdf#page=103 "eq:eftextendedcost"), summarizes the joint comparison. The squared sizes in the following calculation include both bands.

**Estimated by EFT** · The projected compactification weakly violates the selection rules. The small new background it induces also changes the quadratic energy. We include both effects, allowing signs that favor a decrease. **The two indices now mean original and added**, each including its own bulk and wall fields.

| Additional loss estimated over the displacement range | Original–original | Original–added | Added–added |
| --- | ---: | ---: | ---: |
| L, between long waves | 0.015 | 0.0175 | 0.022 |
| B, between long and short waves | 0.015 | 0.0175 | 0.021 |
| H, between short waves | 0.022 | 0.020 | 0.038 |

**Calculated here · Apply the losses directly.** Here Q denotes the symmetric quadratic form after reversing warp rows. Call the total sizes of the original and added variations X and Y. Each is the Euclidean norm of its long and short sizes. For each column of the table the interaction acts on the long and short sizes through the two-by-two matrix with rows (L,B) and (B,H). Cauchy–Schwarz bounds its effect by the matrix norm times the two total sizes. Double the cross term between sectors. For the three columns the norms are at most **0.034, 0.037 and 0.053**. Each cap c exceeds L and H and satisfies (c−L)(c−H) > B².

```
Q ≥ (0.110 − 0.034)X² − 2(0.037)XY + (0.115 − 0.053)Y²
  ≥ 0.030(X² + Y²).
```

After subtracting 0.030 from each diagonal, check 0.046 × 0.032 > 0.037². Apply the estimates separately to physical waves and reversed warp and add them. Cauchy–Schwarz gives X_phys Y_phys + X_warp Y_warp ≤ XY when the sector sizes include both signs. The original energy retains negative curvature along pure warp. The unrounded comparison gives 0.033600. The rounded estimate measures cost per squared displacement of **all** the waves. The 0.47 reduced comparison measures cost per squared displacement of the longer waves after relaxation. Those numbers have different denominators.

**Why keep the short waves?** See [(C.16)](../.paper-cache/main.pdf#page=99 "eq:eft-packet-drive") and [(C.17)](../.paper-cache/main.pdf#page=99 "eq:eft-packet-saving"). In a quadratic model with imposed long amplitude x, the short cost yᵀQy and drive 2x aᵀy give y* = −x Q⁻¹a. The saving is x²aᵀQ⁻¹a = y*ᵀQy*. It bounds ‖y*‖² in the reference norm only with further information about Q. The joint cost covers readjustments of the same short waves when new fields move, without a separate estimate of the derivative of y*.

<details id="inputs-c">
<summary>C. Which matrix entries require EFT judgment?</summary>

**In the paper.** Compare Table 4 and the example of tidal response in Eq. [(C.13)](../.paper-cache/main.pdf#page=97 "eq:omtidalresponse") of Appendix C. Here the waves can also carry fibre momentum.

**Estimated by EFT** · **OM5 response.** Local curvature interactions contain more derivatives than flux interactions. After subtracting the plane's own supersymmetric field, the quadratic response to regular incident waves scales as

```
(q/2) A₀ × 5² × (12 × 5² + 24 × 0.12² × 11²) ≈ 0.06147 .
```

Here the first 5 converts the reference cost into a bound on a gradient. The example uses ordinary local coefficients 12 for flux and 24 for curvature. It allows amplifications of 5 and 11 on each incoming variation by shorter waves. The extra 0.12² comes from two extra derivatives. **Reserved as an allowance** · With a further 0.020 for uncertainties in matching this fits below 0.088. A wall wave reaches the plane indirectly. Allowing a quarter of the bulk amplitude for each wall leg gives losses below 0.021 for one and 0.007 for two. The mode density is computed. The coefficients, amplification and relative wall amplitude are EFT inputs. This is a stiffness test, separate from the 4 ppm estimate on the starting fields.

**Estimated by EFT** · **Other interactions.** Compare the long and the long–short entries with the corresponding sums in Table 4. The two waves in a Hessian can carry opposite fibre momenta. Sum their squared norms over the labels by Cauchy–Schwarz. This avoids multiplying the estimates by a count of independent fibre labels. Allow higher peak amplitudes per harmonic, pressure from both bulk and wall vacuum fluctuations, and local interactions. For example the long bulk estimate excluding the separate OM5 row in Table 4 is 0.133 − 0.026 = 0.107. Here we use 0.129. For the long wall and mixed entries the comparisons are 0.094 − 0.003 versus 0.107, and 0.070 − 0.007 versus 0.080. The long–short entries make similar increases over 0.170, 0.057 and 0.071. The precise increases are estimates of the combined effects. The core response is included once in the long cost with the amplification just described.

**Estimated by EFT · Added short waves.** As a scale check subtract 0.22 and 0.15 from the leading bulk and wall coefficients (0.765,0.890), allowing 0.12 mixing. The resulting quadratic form exceeds the assumed short form in 8.2 by at least 0.0356(u² + v²). This illustrates the size of corrections it allows. The 0.230 loop estimate in the original sector uses different polarizations and overlaps. We have no term-by-term estimate establishing a total loss of 0.22 in the added sector. The proof uses the full bound in 8.2 with bulk–wall mixing included. It permits different combinations of losses. The scale example is only one such combination.

**Estimated by EFT** · **Mixing after symmetry breaking.** L, B and H in 8.3 cover changes of the classical operator due to the small displacement, loop terms that see the identifications, and variation of the matched interactions. As a scale check, the estimated magnetic overlap for a pair of waves from the two different sectors is at most √(0.354 × 0.000212) ≈ 0.0087. The second factor is small because of the added momentum gap. The changes associated with wall and bulk loops are estimated at order 0.007 and 0.006 in the long band, 0.012 and 0.011 for two short waves. Some changes already fit inside the same-sector bounds in §8.2. L, B and H represent joint EFT estimates. These illustrative terms overlap and should not be added as independent worst cases. In particular the code does not infer the nine entries uniquely from these examples.

</details>

### 8.4  How much energy can the fields release?

**In the paper.** §5.5, Table 3, assigns 1.50 ppm to the remaining modes with fibre momentum or wall charge. Appendix C states the estimate after Eq. [(C.29)](../.paper-cache/main.pdf#page=103 "eq:eftextendedcost"). Here we show how the small force and the displacement bound justify it.

Return to the stationary solution in the original sector. The derivative of the energy there vanishes for the original profiles, including the warp. For the added fields it can be nonzero. Denote that residual first derivative by J. **We will bound the stationary energy change using the initial force and the distance the fields move.** We need both.

**Estimated by EFT** · **Force.** From here on the two entries refer to all other neutral fields and root 12, respectively. Use the full force estimates (0.23, 0.71). They include short and long waves together. Why so small? A local interaction on the cover conserves (t momentum, s momentum, Hₘ charge). To exert a force on one of the added fields a perturbative loop has to detect a glide that reverses the label. Even the shorter path traverses half the long y circle. Note D checks the resulting suppression and the weaker suppression for root 12.

**Units matter here.** Let D be the positive local Casimir magnitude in the energy units used for the fields. Both the displacement in gradient norm and the force in the dual norm are quoted in **10⁻⁶√D** here. The 27 ppm estimate in part 7 uses 10⁻³√D. A product of the new units is 10⁻¹²D, or **10⁻⁶ ppm**. The common Einstein-frame conversion cancels in the ratio.

**Motion.** See [(C.30)](../.paper-cache/main.pdf#page=103 "eq:eft-joint-motion") and [(C.31)](../.paper-cache/main.pdf#page=103 "eq:eft-joint-radius"). Use a parameter λ from 0 to 1 to turn on the residual force. More precisely, subtract (1−λ)J·δ from the full functional, where δ measures displacement from the original solution. At λ = 0 that solution is stationary in all directions. At λ = 1 we recover the actual functional. Differentiating the stationarity equations gives the Hessian times dδ/dλ equal to −J. In estimating its inverse we reverse the sign of the warp equation. For example a symmetric physical–warp Hessian with off-diagonal entry b has entries b and −b after the sign reversal. The mixed terms between the warp and physical fields then cancel in the symmetric quadratic form. This lets us use the positive stiffness magnitudes without minimizing over the warp.

**Calculated here · Hand check at the edge of the ball.** At distance 14, integrating the signed Hessian along a straight radius gives at least 2 × 0.030 × 14 = **0.84** of restoring force along that radius. The full residual force on the added fields has norm at most √(0.23² + 0.71²) < **0.747**. The starting point is stationary in every original direction.

Differentiating the stationarity equations along the solution gives ‖dδ/dλ‖ ≤ √(0.23² + 0.71²)/(2 × 0.030) < **12.44**. This is the additional motion of **all profiles**, measured from the original stationary solution. The initial displacement is zero. Smooth continuation by the invertible signed Jacobian cannot reach the edge of the tested ball. We assume a smooth, fixed or smoothly matched space of profiles as the mean fields vary.

**Calculated here · Energy.** Stationarity eliminates the implicit derivative through the profiles. The explicit derivative is J·δ(λ), and the subtracted term vanishes at both endpoints. Integrate using ‖δ(λ)‖ ≤ 12.44λ. In ppm,

```
|change| ≤ ½ × √(0.23² + 0.71²) × 12.44 × 10⁻⁶ < 0.00000465.
```

This bound uses the estimated force and joint stiffness. We assume the usual suppression of macroscopic nonperturbative effects.

**What goes into Table 3?** **Reserved as an allowance** · Keep **1.50 ppm once** as the deliberately larger allowance for restoring the additional sectors. The very small number above is the change from relaxing these fields. Their vacuum fluctuations on the original configuration were already included in the loop estimates.

The distance test, rather than the 1.50 ppm energy allowance, sets the tighter numerical condition here. Note E gives a second check that uses the direction of the force.

<details id="inputs-d">
<summary>D. Where do the two force estimates come from?</summary>

**In the paper.** See §5.5 and the paragraph on approximate momentum and charge conservation before Eq. [(C.29)](../.paper-cache/main.pdf#page=103 "eq:eftextendedcost") in Appendix C.

**Local terms give no new force at the original solution.** On the cover, each interaction conserves the two fibre momenta and Hₘ charge. The local terms and images that preserve these labels cannot drive a single wave with a missing label. Glides A and B reverse the labels. A path sensitive to A traverses at least Y/2 ≳ 3800ℓ₁₁. For B the distance is at least X/2, much larger. Odd-glide loops are already included when estimating the *value* of the energy on the original profiles. Here we calculate their *derivative* into the added sector.

**Calculated here** · **Shorter propagation.** A heat kernel for a path of length d at proper time t contains exp(−d²/(4t)). In `odd_wall` we use 4.6t in the denominator to allow for distortions. Here t denotes integration time, independent of the internal coordinate of the same name. Sum the paths in y with half-integer winding and in v with integer winding. The four reflected directions x,u,t,s give the Gaussian volume factor (4.6πt)²/(XUFW). Multiply by the wall heat density (248 generators, 20 polarizations before cancellations), then differentiate once with respect to a unit bulk or wall wave. The function gives the probe weights explicitly, using the gap to bound field amplitude by gradient divided by momentum. For example √23 allows the normal harmonics to add coherently. The momenta in these weights extend up to 0.36. The numerical integrals agree on refinement.

In the force units of 8.4, the leading wall estimates are **0.00883** into the bulk and **0.00199** into the wall. This integral extends to proper time 2.35 × 10⁶. The excluded interval below 10⁴ is exponentially suppressed by the half-y winding. **Estimated by EFT** · Interactions including two wall vertices give estimates of order 0.008 and 0.002, respectively. Allowing for further interactions, mixed propagation and uncertainties gives short-propagation estimates 0.18 and 0.046. The last figures are EFT estimates.

**Longer propagation.** A single insertion in a loop reversing label n must supply 2n. For an Hₘ-neutral fibre wave the circulating state therefore has nonzero fibre momentum. Even allowing smaller effective kinetic coefficients, the exponential suppressions at the switch to the long-time estimate are at least exp(−52.68) on the wall and exp(−14.71) in the bulk. This follows by multiplying the reduced proper time by the kinetic coefficient and the gap squared. The suppression concerns the circulating state in this process. It need not apply to every line of a general diagram.

For root 12 the circulating state can instead carry Hₘ charge ±1. We claim no such fibre suppression. Evaluate the long-time wall integral in `ir` with the smaller gauge amplitude of this probe, 5.65 × 10⁻⁶, and a derivative-free insertion of 4 × 10⁻⁷. For an insertion f and a positive measure dν, Cauchy–Schwarz gives

```
|∫ f dν| ≤ √[(∫ dν)(∫ |f|² dν)] .
```

**Calculated here** · The second factor under the square root is twice the paired-insertion quadratic estimate. The first uses the integrated density of circulating states. Using the peak density estimate for the paired insertions and the mean for the first factor gives **0.361**. Even using the peak in both gives **0.518**.

**Estimated by EFT** · **Combined estimates.** Use 0.23 for the rest and 0.71 for root 12. Together these allow for propagation over the full range, interactions and matching uncertainties. They bound the joint force in each sector across all wave labels. The integrals explain the scale and why we make a larger allowance for root 12. The precise combined caps rely on EFT judgment. `force_checks` separately illustrates how small even a semiclassical weight exp(−135) is after allowing large prefactors. Suppression of macroscopic saddles and absence of new core degrees of freedom remain assumptions.

The first estimate, 0.23, exceeds the short-propagation estimate 0.18, and the leading long path has the exponential suppression above. For root 12, even 0.518 + 0.046 = 0.564 lies below 0.71. These comparisons motivate the extra room. They do not sum all diagrams or independently bound every interaction. Note E tests how much larger the forces could be before the displacement test loses its margin.

</details>

<details id="inputs-e">
<summary>E. How much room is there in the displacement bound?</summary>

Scaling both force estimates alone by 1.1255 would reach the radius in the simple 0.030 test. We can sharpen this test without changing any entry. The applied force lies entirely in the added sector. Let v = (vₒ,vₐ) be the two nonnegative sector speeds and let M be the two-by-two comparison of 8.3. Pair the differentiated stationarity equations with the velocity after reversing warp rows. Writing q for the smaller eigenvalue of M gives

```
2 vᵀMv ≤ ‖J‖ vₐ,     vₐ² ≤ (M⁻¹)ₐₐ vᵀMv,     q ‖v‖² ≤ vᵀMv.
Hence ‖v‖ ≤ (‖J‖/2) √((M⁻¹)ₐₐ / q).
```

The middle inequality is Cauchy–Schwarz in the M norm. The nominal rounded matrix gives speed below 10.05. [Off-shell note 5](Offshell.md) uses this sharper test when varying specified derivative estimates. The [joint 10% test](Assumptions.md) varies the original interaction estimates and the two short response factors. It keeps the 0.28 hypothesis, added-sector costs and couplings, residual forces, L, B, H, and charged and kinetic loss estimates fixed. With those inputs the speed stays below 12.86. This test gives no common 10% tolerance on all the hypotheses.

</details>

### Charged wall field

**In the paper.** §5.4 ends with “One wall mode deserves separate attention.” See also the charged-vector discussion in §5.5 and after Eq. [(C.29)](../.paper-cache/main.pdf#page=103 "eq:eftextendedcost") in Appendix C.

The neutral modes have passed both tests. For a Vₘ-charged wave the remaining question is whether the magnetic field could overcome the positive orbital energy. The potentially dangerous polarization feels B_L = 4π/(3XU). Both lowest orbital states are even. Odd parity and transversality together raise the orbital bound to 7B_min. To see the factor seven, write the positive orbital Laplacian as R†R+B for the covariant lowering operator R. Commuting R and R† costs 2B. Odd states have no kernel and hence R†R ≥ 2B_min. Even excited states have R†R ≥ 4B_min by applying R into the odd space. For the allowed odd polarization, Rψ is orthogonal to the even kernel by the gauge condition. Commuting once more gives 6B_min, and the Laplacian adds B. If the other momenta are nonzero the gap suffices. Charge conservation forbids a tadpole.

**One test for the combined wave.** At each φ apply the curl, spin and boundary stress estimates to the entire projected wave. In `charged_floor`, ξ is the fraction of the total covariant gradient cost in the dangerous polarization. For unit total gradient, the wave has rms at most 1/q where q = 0.993 √B_L / √(1−6ξ/7). The spin bound relative to that gradient is 1.006ξ/(0.986 × 7) in each of the two places it enters. [Classical note 6](Classical.md) gives the twist, fourth-norm product bound and pressure estimates. Keep the smooth and varying pressure limits 0.52 × 10⁻⁶ and 2 × 10⁻⁶, including the EFT allowance on the interacting boundary stress.

**Which background?** Before the additional motion in 8.4, the original stationary wall displacement has orthogonal long and short reference gradients. With long cap r and short cap 0.85, their combined size is at most h = √(r² + 0.85²). For r = 1.03 this gives h < 1.35. With an upper bound R on h the code uses 10⁻³R√D/√(π/Z) for the change of connection in gradient norm. For the change of field strength it verifies

```
1.105 × 10⁻³ h + 0.240 × 0.00245² < 1.15 × 10⁻³ R.
```

This retains the full commutator allowance from `check_classical_action.py` and the code keeps the separate field residual 3 × 10⁻¹². The decrease in R does not reduce the stress estimate.

**Estimated by EFT** · Assume the orbital, gauge and product estimates apply to all the projected superpositions in this test. In the same norm let the long and short sizes l and s satisfy l² + s² = 1. Bound the interaction losses and the changes from the subsequent neutral motion throughout the radius 14 of 8.4 by the quadratic form on (l,s) with matrix

```
[ .110  .086 ]   [ .025  .030 ]
[ .086  .200 ] + [ .030  .040 ].
```

The second matrix includes changes of the original profiles and mixing induced by the added fields. This assumption covers any change of the projection when transferring the estimate to the final background. The spectral norm of the sum is below 0.31483. Subtracting it from the combined-wave bound accounts for both bands without assigning separate classical costs to them.

**Calculated here** · `check_geometry.py` uses 80 slabs of the mean-field region and 1,000 closed intervals of ξ, checking the sign of the curl bound before squaring. The following lower coefficients per squared covariant gradient are rounded down. The last two rows use the same stress and loss estimates.

| Original wall displacement | r | R | Before losses | After losses |
| --- | ---: | ---: | ---: | ---: |
| Nominal stationary solution | 1.03 | 1.35 | 0.43726 | 0.12244 |
| Solution in the joint sensitivity test | 1.10 | 1.41 | 0.42549 | 0.11066 |
| Entire original displacement box | 1.60 | 1.82 | 0.33162 | 0.01679 |

For the other charged families `extra_mode_inputs.other_charged` uses the larger radius 2.10 and a gap of 0.00071. It retains more than 0.27 after the same losses.

### Kinetic energy

**In the paper.** Appendix C, “Kinetic energy,” follows the additional-mode test. Section 5.5 uses this result in the discussion of kinetic energy and the lightest massive spin-two mode.

At the vacuum consider physical velocities after solving the lapse, shift and form constraints, removing gauge directions and reducing higher time derivatives in the EFT. Include the short profiles induced by a light-field velocity. We assume the following trace, projection and loss estimates hold on this space, including boundary terms.

In a time gauge with spatially constant total trace d, let a and b be the traces of the three external and seven internal metric velocities, and c the warped mean of 2a/3 + b. Einstein normalization gives c = 0 at leading order. With T equal to half the mean squared metric velocity plus the positive form and gauge electric energies, the gravitational subtraction is d²/2. Use T = T_long + T_short with the mean traces in the long sector. Cauchy–Schwarz applied to each diagonal block gives

```
2 T_long ≥ 3(d − c)² + (−2d + 3c)²/7 .
```

**Estimated by EFT** · Completing the square in d and allowing |c| ≤ 0.12 √(2T) yields |d|/√(2T) ≤ √(7/25) √(T_long/T) + (27/25) × 0.12. The script minimizes the resulting parabola to verify T − d²/2 ≥ 0.55 T_long + 0.91 T_short. [Interaction estimates](Physical.md) motivate direct losses 0.16 and 0.43, mixing 0.31, and a further 0.14 for uncertainty in the short projection.

**Calculated here** · On (√T_long, √T_short) the resulting comparison has diagonal entries 0.39 and 0.34 and off-diagonal −0.31. Its smaller eigenvalue exceeds 0.05399, giving a lower bound of 0.05399 T. Completing the square in √T_short gives the separate bound (0.39 − 0.31²/0.34) T_long > 0.107 T_long for nonzero long velocity. `check_extra_modes.py` checks both inequalities. Unitarity of the unresolved high-frequency dynamics and absence of additional light poles remain assumptions.

### Putting the energy comparison together

**In the paper.** Appendix C, “Comparison with the homogeneous well,” Eq. [(C.32)](../.paper-cache/main.pdf#page=104 "eq:eftappendixsum"). Return to §5.5, Table 3 and Eq. [(5.44)](../.paper-cache/main.pdf#page=63 "eq-satisfies-bound"), and the criterion in §5.3, Eq. [(5.31)](../.paper-cache/main.pdf#page=51 "eq:eftwelltest").

At each choice of the mean fields, the profiles have a nearby local minimum after solving the warp constraint. We can now compare the energy there with the leading formula. In ppm of the local Casimir magnitude, the estimates add as follows.

| Change in the energy | Allowance (ppm) | Source |
| --- | ---: | --- |
| Corrections on the matched profiles | 223.30 | **Model input or derived bound** · Parts 3 and 6. Add 0.30 and 223. |
| Short-wave response | 19.76 | **Model input or derived bound** · Part 7. Upper bound using the restricted inverse pairing. |
| Long-wave response | 27 | **Model input or derived bound** · Part 7. Round up the larger magnitude of the two shifts. |
| Loops at very low four-dimensional momentum | 7 | **Estimated by EFT** · Part 6. Both long proper-time tails counted once. |
| Restoring the additional modes | 1.50 | **Reserved as an allowance** · Part 8.4. Compare with the neutral relaxation bound and the charged-field test. |
| **Sum** | **278.56** | **Calculated here** · `check_relaxation.py` adds the magnitudes. |

**The rounded total is 279 ppm, below 405 ppm.** By part 2, the relaxed energy stays positive throughout the region and every boundary point has a lower-energy competitor. Its minimum therefore lies in the interior. At each nearby choice of mean fields we have already minimized locally over the profiles. Varying the mean fields and profiles together cannot lower the energy there.

**Alternative short-energy check.** At fixed matched longer profiles, use 0.28 instead of the restricted inverse pairing for the short energy. Compare the stationary saddle to the same physical point at zero independent warp for a lower bound, and to the same warp at zero physical displacement for an upper bound. Completing the square gives (6.006² + 0.599²)/(4 × 0.28) < 32.54 ppm. Replace only 19.76 by 32.54 in the table. The result is 291.34 < 292 < 405 ppm. We keep all other hypotheses, including the driven displacement bounds.

**Scope of the conclusion.** This establishes a metastable de Sitter minimum at the stated EFT accuracy. It uses the combined estimates on forces, stiffness and response over the tested range, regularity of the matched constrained solution and semiclassical suppression. Symmetry-protected periodic directions can remain flat.
