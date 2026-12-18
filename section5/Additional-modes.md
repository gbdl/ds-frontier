# Part 8 of the verification guide

[EFT assumptions and estimates](Assumptions.md) · [Off-shell variations and sensitivity](Offshell.md)

[Classical derivations](Classical.md) · [Interaction estimates](Physical.md) · [Two-derivative profile calculation](independent/reader12/section.md)


This extract reproduces part 8 of [the full guide](Methods.md). You can read either copy.

See [the four labels](README.md#where-each-number-comes-from) for how to read the estimates.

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
