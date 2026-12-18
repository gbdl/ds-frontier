# Checking the twist-four minimum

For the separate [sensitivity tests](Sensitivity.md) of short-wave costs, kinetic losses and displacements, run `python check_sensitivity.py`.

Part 8 supports the joint neutral comparison in §5.5 and Appendix C. Begin with the [joint comparison](Additional-modes.md), the [source and loop estimates](Short-packets.md) or the [§5.1.2 cutoff comparison](cutoff/even_u/Reader.md).

The [paired manuscript](../.paper-cache/main.pdf) accompanies these calculations. For the direct local calculation in §5.1, Eqs. [(5.25)](../.paper-cache/main.pdf#page=47 "eq:kk-direct-bounds") and [(5.29)](../.paper-cache/main.pdf#page=48 "eq:kk-direct-energy"), use the [Stability12 guide](../Stability12/README.md). The energy comparison here covers §§5.2–5.5 and Appendices B–C. The complementary classical calculation is in `independent/`.

For the wrapped-area Hessian in §4.3, run `python wrapped_area_test.py`. For §4.4 and the scale table in the introduction, run `python physical_scales.py`. These use the same minimum as `check_minimum.py`. Compare with [scales-output.txt](scales-output.txt) and [area-output.txt](area-output.txt). The separate VolumeBarrier supplement covers §5.6.

## Vacuum energy and Hubble scale in §5.5

Run `python check_finite_well.py` for the [derivation and numerical bounds](Methods.md#vacuum-energy-and-hubble-scale-at-the-corrected-minimum). The last lines give the range for the minimum anywhere in the well. Under the 279 ppm estimate of Table 3, the vacuum energy in Planck units lies between about 4.2 × 10⁻³⁵ and 9 × 10⁻³⁵. The corresponding Hubble scale lies between about 3.7 × 10⁻¹⁸ and 5.5 × 10⁻¹⁸. The 405 ppm comparison separately tests existence. The [recorded run](example-output.txt) includes both.

## Other calculations in the paper

Install the dependencies in `requirements.txt`. Run these commands from this folder. Run `python run_checks.py` for the 26 grouped checks.

| Where | Command | Result |
|---|---|---|
| §4, including Tables 1 and 2 | `python check_spectrum.py` | Fits the fields, evaluates the vacuum energy and Hubble scale, then prints the eleven eigenpairs of the static Hessian divided by the energy. These vectors use the coordinates of the two tables. The seven mass estimates in §4.4 hold the angles fixed. |
| §4 convergence | `python check_spectrum.py --convergence` | Repeats the calculation with two proper-time splits of the winding sum and solves again for the saddle. Add `--paper path/to/main.tex` to compare the results with the printed tables and Eqs. [(4.25)](../.paper-cache/main.pdf#page=35 "eq:minimum-numericalpoint")–[(4.26)](../.paper-cache/main.pdf#page=35 "eq:minimum-invariantenergy"). See [output](spectrum-output.txt). |
| Figure 2 | `python plot_source_profiles.py --output ../plots` | The projected array and the isolated pole, using the fixed lengths `L_REF` of the figure. |
| Figure 4 | `python plot_energy_well.py --output ../plots` | The central trial and the two energy slices. The allowed change is 405 ppm of the local Casimir magnitude. The vertical axis uses the same fixed energy unit at every point. Both plotting commands give a PDF and the [plotted data](figure-data/). Figures 1 and 3 are schematics. |
| Appendix D.4 | `python check_endpoint.py` | SymPy evaluates the Ricci scalar, the Einstein and Gibbons–Hawking–York boundary variations for each orientation, and the wall stress for fixed coordinate flux. See [output](endpoint-output.txt). |
| §5.5 and Appendix C | `python force_and_stiffness_inputs.py` and `python check_two_loop.py --details` | [Sources of each row](Inputs.md#the-eight-eft-estimates) and worked examples. |

The finite sum with cutoff 3800 reproduces the displayed §4 minimum and eigenpairs. The full numerical coordinates appear in [the spectrum output](spectrum-output.txt). Use these when taking derivatives. The printed radii and shears reproduce Eq. [(4.26)](../.paper-cache/main.pdf#page=35 "eq:minimum-invariantenergy") by direct substitution, as the script checks with `--paper`. Rounding the lengths more coarsely can move the configuration along the stiff direction in Eq. [(4.29)](../.paper-cache/main.pdf#page=35 "eq:stiff-square-direction"). The finite sum and both resummations agree at the precision printed in the two tables and give 7.02 × 10⁻³⁵ in Planck units. Each resummation uses a direct lattice sum at large proper time and a dual sum at small proper time. The half-period shifts give the factor $(-1)^{\sum_i k_i}$ in the dual sum. We vary the split, exponential cutoff and step for differentiating the gradient. Agreement tests numerical convergence. The local test in §5.1 uses its own fixed trial point and winding tail bound.

[Exact flux tuple for the specified wall and links](Exact.md) · [Wall propagators and short waves](Boundary.md) · [Flux construction, parity and full-range numerical test](Sector.md)

[Off-shell variations and sensitivity](Offshell.md) · [Full model and appendices](../.paper-cache/main.pdf)

Start with the [EFT assumptions, estimates and conclusion](Assumptions.md). The [69 ppm worked calculation](Higher.md) explains the forces and stiffnesses and can be run with `python check_two_loop.py --details`. The 26 checks in `run_checks.py` cover the well, matched profiles and EFT estimates. The separate classical calculation in `independent/` uses its own force and curvature estimates and shares the magnetic projection and algebraic checks with the other packages.

[Classical derivations](Classical.md) · [Interaction estimates](Physical.md) · [Two-derivative profile calculation](independent/reader12/section.md)


**What must survive?** **Reserved as an allowance** · Even if the energy shifts by 405 parts per million (ppm) of the local Casimir magnitude, the entire trial region stays positive and each point on its boundary has a lower-energy competitor. At each choice of mean fields, we estimate the energy change in two steps. First check the formula on the matched fields. Then let the fields move, imposing the warp constraint. **Calculated here** · Given the stated classical bounds and EFT estimates, the total is at most **279 ppm**, leaving **126 ppm**.

[**Inputs and hand checks**](Inputs.md) · Every numerical input to the scripts is included. The calculation uses both classical operator bounds and EFT estimates. Follow the classical derivation from the action to the numerical bounds. The accompanying interaction estimates show where EFT judgment enters. See the input guide for the values, their uses, and three classical bounds you can check by hand. [Energy and derivative estimates (CSV)](EFT-inputs.csv).

This package accompanies §5 and Appendices B and C. The numerical checks run offline on a CPU once the Python dependencies are installed. You can read [Methods.md](Methods.md) and the [recorded output](example-output.txt) without running anything.

**Read straight through.** Parts 1–8 form one continuous guide. In [part 8](Methods.md#8-do-other-modes-have-restoring-forces-and-positive-kinetic-energy) the four steps for the additional modes lead directly to the charged-field and kinetic checks and the final energy comparison. Optional notes A–E open in place. Each “In the paper” pointer gives the corresponding passage or equation in the paper. The numbers 1–8 and 8.1–8.4 belong to this guide.

## Where each number comes from

Part 7 bounds the cost per squared long displacement after relaxation. Part 8.3 bounds the cost per squared displacement of all the waves. The latter uses the additional short-wave restoring assumptions in 8.2.

| Label | How to read it |
| --- | --- |
| **Calculated here** | Evaluate a formula or inequality with the stated inputs. A computed bound need not be attained. |
| **Model input or derived bound** | Use the model data, a result from another calculation or a stated analytic estimate. The source identifies the input. |
| **Estimated by EFT** | Use matching or power counting to estimate an interaction. The guide explains the adverse choices and what remains a judgment. |
| **Reserved as an allowance** | Set aside room in a comparison. The allowance is neither a predicted correction nor a threshold for instability. |

The labels apply to the number or group of numbers named beside them. Where we supply a classical operator estimate, we give the inequality or the coefficient used in the code. An analytic input can be stated without being independently derived by the script. For an EFT estimate, “conservative” describes how we allow an effect to be larger or more adverse. It does not guarantee a bound on an unknown coupling.

In the HTML guide, **Recorded results** opens the relevant lines of the run. Follow the part, note or Python filename there to see the reasoning or source. The default run and each group print the same labels. Individual scripts print their underlying numerical output.

## First run

From `section5/` with Python 3.12 on macOS or Linux run

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python run_checks.py
```

On Windows use `py -m venv .venv`, then `.venv\Scripts\activate` in Command Prompt and the same last two commands. The recorded run used Python 3.12.16, NumPy 2.2.6 and SciPy 1.17.1. Small differences in the last digits are normal. An exceeded bound stops the run. Keep assertions enabled.

## Choose a question

| Command | Where to read | What to look for |
| --- | --- | --- |
| `python run_checks.py well` | §§5.3 and 5.5, energy-well figure | Corrected energy and Hubble ranges. Positive floor, positive boundary gaps after the 405 ppm allowance, including both Wilson endpoints. Also the energy ratios used in Appendix C. |
| `python run_checks.py matched` | §§5.4–5.5, first row of Table 3 | At fixed profiles the omitted classical energy is below 0.00523 ppm at radius 16. Varying the regulator still fits within 0.30. |
| `python run_checks.py classical` | Appendix C, toy action through [(C.10)](../.paper-cache/main.pdf#page=94 "eq:eftclassicalbulkchange") | Compare the exact toy shift with its bound. Reconstruct the forces and the classical stiffness estimate 0.936. |
| `python run_checks.py eft` | §5.5, Tables 3 and 4, [(C.13)](../.paper-cache/main.pdf#page=97 "eq:omtidalresponse") | See which quantities come from the winding sum, heat integral and mode count, and how estimated couplings enter. |
| `python run_checks.py modes` | Appendix C, extending the stability test | Check the gaps, source overlaps, glide suppression, stiffness of mixtures, induced displacement, energy and kinetic sign. |
| `python run_checks.py result` | Remainder of Appendix C | Inspect the inputs, eliminate shorter waves, bound the motion and energy, and check the other sectors. |

Each group can run by itself. **Start with `classical`** to understand the method. **Start with `result`** to check the inference from the tables. The latter does not run the other groups. Each script can also run individually. To redraw the energy-well figure, run `python plot_energy_well.py`. This optional command writes `energy-well.pdf` beside the script.

## What passing means

The scripts evaluate the explicit homogeneous potential and matched-profile bounds, differentiate bounding functions, and combine the stated estimates. Only the homogeneous Hessian and small bounding matrices are diagonalized. The estimates of short-distance operators, the remaining loop terms and the response of shorter waves enter as physical inputs. Most numerical estimates use floating-point arithmetic. The sensitivity tests use exact rational inequalities, and the classical profile and cutoff checks also use Arb interval arithmetic. The two cuts in the figure illustrate the well. The check over the whole region uses Taylor remainders and analytic inequalities.

One useful experiment is `python check_relaxation.py --motion-loss 0.05`. It increases only the third classical loss from 0.0285 to 0.05. With everything else held fixed the rounded total becomes 280 ppm. A failed inequality in such an experiment means the particular comparison no longer suffices. It does not demonstrate an instability.

## Complementary classical check

From `section5/independent`, run the three commands in the [classical profile calculation](independent/reader12/section.md). The same commands are part of the full reproduction run. The coordinate data are in `well12/axes.txt`. The cutoff and profile calculations share several routines, including the winding sum and magnetic projection.
