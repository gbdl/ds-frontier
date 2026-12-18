# Inputs for §5 and Appendices B–C

[Wall propagators and short waves](Boundary.md) · [Construction of the flux sector](Sector.md)

[Worked 69 ppm estimate](Higher.md) · [EFT assumptions and estimates](Assumptions.md) · [Off-shell variations and sensitivity](Offshell.md)

[Classical derivations](Classical.md) · [Interaction estimates](Physical.md) · [Two-derivative profile calculation](independent/reader12/section.md)


At each choice of mean fields, how much can the relaxed energy differ from the leading potential? The homogeneous minimum survives a change of up to **405 ppm** of the local Casimir magnitude, with either sign. Using the inputs below, the comparison gives **279 ppm**. The code tests the two numbers independently. No numerical input file has to be obtained separately.

**What a successful run establishes.** You can reproduce the comparison, including the checks that the profiles settle within the tested ranges, given the specified classical inequalities, source matching and EFT estimates. The six classical notes derive the estimates for the initial slopes and quadratic coefficients and explain how the action bounds change across the test region. Read the operator estimates alongside the numerical checks. The wall pressure includes a regular interacting impulse estimated by EFT. The independent calculation has a smaller domain and uses the two-derivative action throughout.

## Where to find the inputs

| Question | Values and assumptions | Where to inspect them |
| --- | --- | --- |
| Which model and which region? | Flux sector, reference lengths, shears, winding rules, interval in the soft coordinate, ball in the other metric directions and endpoints of the wall Wilson amplitude. The reference lengths set coordinates, and the code fits the minimum again. | Part 2. See `check_minimum.py`, `check_finite_well.py`, `check_geometry.py`. |
| Which starting fields? | The periodic Poisson solution, subtraction of the mean charge, and fit to the flux, curvature and wall profiles. Radius 16 is an exterior matching convention. The uniform ball regulates integrals. Charge and tension fix the monopole outside the ball. | Part 3. See `check_warp_overlap.py`, `check_flux_square.py`, `check_classical_remainder.py`, `check_source_profiles.py`. |
| How strong are the classical forces and restoring terms? | The two Bianchi inequalities, wall field and stress estimates, and the upper function for the change of the Hessian. The slopes are bounded at the matched fields and the stiffness over the displacement range. | Parts 4–5. See `check_classical_forces.py`, `check_stiffness.py`, `check_norm_inputs.py`, `check_motion.py`. |
| Which loop and source effects are estimated? | Eight sets of energy and derivative estimates. Ordinary coefficients, wall and bulk scales of 0.50 and 0.75 in inverse Planck lengths, and no additional light mode of the frozen OM5 core. | Part 6. See `force_and_stiffness_inputs.py`, `check_sources.py`, `check_loop_ingredients.py`, `wall_recipe.py`. |
| How far can the profiles move? | Use 1.34 for the enlargement of the short displacement and 1.80 for the enlargement of the effective inverse stiffness between coupled variations. These estimates concern the specified drives and pairings. For any further readjustment use the uniform short costs in part 8.2. See the [source and loop check](Short-packets.md). | Part 7. See `run` in `check_relaxation.py`. |
| Which other modes are covered? | Waves with momentum on the wrapped torus, wall components outside the first sector, the charged-vector spin term and kinetic signs. The 1.50 ppm allowance is counted once. | Part 8, notes A–E. See `extra_mode_inputs.py`, `check_extra_modes.py` and `charged_floor` in `check_geometry.py`. |

### How to read the EFT input table

The eight rows in `EFT-inputs.csv` reproduce `ROWS` and `LONG_SHORT` in `force_and_stiffness_inputs.py`. The Python definitions are the inputs used by the calculation. The CSV is a copy for reading. The individual classical estimates, momentum sums, cutoffs and additional-mode inputs live in the files listed above.

At fixed mean fields, one ppm is one millionth of the positive Casimir magnitude. A unit displacement costs one ppm in the reference gradient and flux squares. In the table, **value** is in ppm, **force** bounds the slope in ppm per unit displacement, and **cost** is a possible loss of quadratic coefficient in these units. For forces, bulk includes the independent warp. A mixed coefficient m contributes up to 2m times the product of the two displacements. **Long–short** means a coupling between waves in the two momentum ranges. The 7 ppm of long-wavelength loops belongs to the relaxed fields. Remove it from the 230 ppm sum before forming the 223.30 ppm estimate on the starting fields.

## The eight EFT estimates

Read each row across the [input table](EFT-inputs.csv). After the energy come four force estimates (long bulk, long wall, short bulk, short wall), three losses of stiffness (bulk, wall, mixed) and three couplings of long to short waves in the same order. [Classical](Classical.md), §§4–5, gives the reference stiffnesses and norm conventions. [Offshell](Offshell.md) explains how the force and stiffness estimates change with the fields.

| Energy in local ppm | Where the estimate enters | What a reader can check |
|---|---|---|
| 25 | Local wall terms | [Physical](Physical.md) §1 and [Boundary](Boundary.md) give the wall response. See `check_boundary.py` and `wall_recipe.py`. |
| 4 | Tidal response of the planes | [Physical](Physical.md) §1 and [Offshell](Offshell.md) §4 give the regular field and matching assumptions. See `check_sources.py`. |
| 23 | Wall loop | [Physical](Physical.md) §2 treats the spin trace and proper times. See `check_loop_ingredients.py` and `check_wall_pressure.py`. |
| 90 | Bulk loop | [Physical](Physical.md) §2 and [Offshell](Offshell.md) §3 treat winding paths and their variations. See `check_loop_ingredients.py` and `check_off_shell.py`. |
| 69 | Higher loops | [Higher](Higher.md), [Boundary](Boundary.md) and `check_two_loop.py --details` give the differentiated examples. [Assumptions](Assumptions.md) §2 splits every column into contributions with wall lines and pure bulk contributions. |
| 11 | Local and threshold contributions | See the 11 ppm estimate in [Physical](Physical.md) §2 and the scales in `check_eft_scales.py`. |
| 7 | Long-wavelength loops | See long propagation in [Physical](Physical.md) §2. Count this once on the relaxed fields. |
| 1 | Normalization and other effects | See Einstein normalization in [Physical](Physical.md) §2 and `check_frame_bounds.py`. |

The estimates allow for terms beyond the explicit kernels. For example the reflected term in Appendix C contributes about 13 ppm. Its variation weight 0.0147 gives a slope about 0.19 and a quadratic coefficient about 0.0014. For the entire higher-loop row we allow 35 + 34 ppm in energy, 0.62 + 0.53 for the long bulk slope, and 0.018 + 0.008 for the bulk stiffness loss. The step from the example to the allowances uses power counting. The unknown coefficients, the response at the sources and the short-wave factors 1.34 and 1.80 are physical inputs. See [Assumptions](Assumptions.md) §§1–3.

`force_and_stiffness_inputs.py` checks the sums. `check_relaxation.py` propagates these choices through the coupled stability test. In the combined distribution `check_paper.py` compares the CSV, Python inputs and paper entries and recomputes the energy allowance and least stiffness. This separates a check of transcription from the physical justification for the numbers.

## Why the warp enters with the opposite sign

Fix the mean fields and take the energy in units of the squared four-dimensional Planck mass. Call the functional before solving the constraint F(χ,p). The internal profiles change by χ and the external warp multiplier changes from u₀ to u₀(1+p). The starting value u₀ varies in space. At fixed χ the warp-gradient term contributes a negative multiple of the integral of |∇(u₀p)|² at second order. The other terms must leave this sign intact on the allowed mean-zero variations.

Write J for the initial warp slope and L for minus the warp Hessian. With L positive the quadratic calculation is

    F(χ,p) − F(χ,0) = Jᵀp − pᵀLp/2
    p* = L⁻¹J,    F(χ,p*) − F(χ,0) = JᵀL⁻¹J/2 ≥ 0.

For a nonlinear functional use a lower bound λ on the eigenvalues of minus the warp Hessian throughout the step. Integrating twice along the step bounds the increase by ‖J‖²/(2λ). The corresponding physical-profile estimate bounds a decrease. Thus the relaxed energy lies between the minimum at p = 0 and the warp maximum at χ = 0. In part 7 take the larger of the downward and upward excursions. They bound opposite sides of the same energy change.

## What still requires analytic or physical judgment

**Classical estimates.** The classical notes work through the Bianchi inequalities, the wall extension and the variations of the action. Notes 4–5 give the recipe for the change of the Hessian and the couplings across bands. Note 6 treats the extra polarizations and the pressure. The numerical comparison tests the sizes obtained from these analytical estimates. Readers should check the choice of physical gauge and the coefficient estimates in the action as well as the arithmetic.

**EFT judgment.** In parts 6–8 inspect the combined derivative bounds, the estimated response of shorter waves, the forces on the additional modes and the kinetic losses. For example the momentum sum constrains the size of a wave at the wall. How strongly a higher-derivative wall interaction couples to that wave also depends on its coefficient. The choice of UV scale alone does not determine the entries in the EFT table. The argument uses regular continuation of the matched constrained solution, the stated spectrum at the cores and semiclassical suppression of other effects.

## Three classical estimates you can check by hand

Run `python check_norm_inputs.py`, or look at the start of the recorded `check_stiffness.py` output. These estimates apply in the mean frame to the original sector, independent of the two wrapped coordinates. The separate estimates in part 8 cover the other modes.

**1. How high can a wave peak?** Expand a scalar component in Fourier modes on the transverse cover. Measure spatial averages with volume normalized to one. If the constant mode is removed, Cauchy–Schwarz and Parseval give

    peak |ψ| ≤ (Σ 1/|p|²)½ × rms |∇ψ| .

Here p is proper momentum. The sum includes only the retained nonzero modes. Without removing the mean, a constant field could have any amplitude and zero gradient. For the upper bound we keep all cover modes through P = 0.36 in inverse Planck units, even if some are projected out. Each pitch kᵢ is 2π divided by the largest period in direction i anywhere in the trial region. Smaller pitches increase the bound.

For fixed labels along u, v, z, call the length of their momentum vector c. For c > 0 the remaining x, y momenta lie in a disk of radius √(P² − c²). Shears can shift the lattice in the disk. Along each axis the sum of a symmetric decreasing function is at most its peak plus its integral divided by the pitch. To see this, count points above each possible value of the function. An interval of length d holds at most 1 + d/k points. Integrate this count over the values. Applying the rule on both axes to 1/(c² + pₓ² + pᵧ²) gives

    1/c²  +  2(1/kₓ + 1/kᵧ) arccos(c/P)/c  +  2π log(P/c)/(kₓ kᵧ).

The three terms come from the peak, the two axis integrals, and the disk integral. For c = 0 the lattice is unshifted. Sum the nonzero pure x modes using Σ 1/n² = π²/3 over signed nonzero integers. For each nonzero y row extend the x integral to infinity. This overcounts and gives the last line of `fourier_bound`. Test the ordinary lattice and the shifts by thirds along u and v separately. The largest result is below **2.101 × 10⁶**, within the **2.17 × 10⁶** used in part 5.

**2. How large can a bulk wave be at the wall?** At z = 0, all its normal harmonics can add in phase. At fixed tangential momentum, bound their sum by Cauchy–Schwarz as above. Multiplying by the smallest tangential pitch k = 2π/X, the nonzero normal harmonics contribute at most π²(Z/X)²/3 to the squared bound. For nonzero tangential momentum the zero normal harmonic adds at most 1. For the wall average the tangential momentum must vanish. Then the missing constant mode removes the 1. Taking square roots, the two bounds on k times the wall rms and absolute wall mean, per unit bulk rms gradient, are below **1.002** and **0.00030** respectively.

**3. How much can a change of frame affect a flux component?** A four-form with three transverse indices and one parallel index changes with the sum of the corresponding log frame eigenvalues, up to a sign. Each block has fixed determinant, so its log eigenvalues sum to zero. Selecting r indices out of n is equivalent to using the indicator of those r entries minus r/n on every entry. Its squared length is r(n − r)/n. The two blocks have dimensions five and six, including the compensating rescaling of the four external directions. Cauchy–Schwarz bounds the absolute eigenvalue sum by

    √(3 × 2/5 + 1 × 5/6) × combined Frobenius norm of the log frame changes.

The coefficient is below **1.426**, within the **1.47** used in parts 4–5. This checks the frame factor for the one-leg square. It does not bound the entire change of the Hessian by itself.
