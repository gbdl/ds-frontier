# A Frontier de Sitter model in M theory

G. Bruno De Luca, Eva Silverstein and Gonzalo Torroba

This repository contains numerical calculations, reference data and Lean proofs for the twist-four compactification. Start with the [notation guide](Notation.md), [equation index](Equations.md) or [Lean equation guide](Lean-equations.md).

## Quick start

From the repository root, use Python 3.12 with assertions enabled. Leave `PYTHONSAFEPATH` unset for scripts that import neighboring files.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py
```

The runner uses the supplied survey tables. It checks the homogeneous fit, the 36 normalized trace entries, the numerical bounds and two figures. With the manuscript available it runs 30 commands, including direct comparisons to the paper. For example, the well calculation reports the tolerance actually used at each expansion center. The runner compares both the existence and vacuum tests with the allowances stated in the paper. It reads the final Appendix C inequality separately from the budget table, so a mismatch in either location fails the run. The Lean proofs and HTML checks have separate commands below.

- Use `python reproduce.py --paper path/to/main.tex` to select a local manuscript.
- Use `--output ../twist-four-results` to keep the numerical outputs, plots and transcript differences.
- Use `--from-scratch ../twist-four-rebuild` to regenerate and compare all 19 survey tables first. Add `--jobs 1` to run the producers sequentially. Both output options require a new directory outside the repository.
- Add `--strict` to require line-for-line transcript matches. The reference transcripts use Python 3.12.16 on Linux AArch64 with the pinned packages. Python versions and numerical libraries can change the printed digits. By default the runner reports text differences and enforces the numerical tests in the scripts and the figure-data comparisons.

### Manuscript and offline reader

After an explicit `--paper` path, the lookup order is `../arxiv/main.tex` and then the identifier in [arxiv-id.txt](arxiv-id.txt). A versioned arXiv identifier of the form `YYMM.NNNNNv1` selects a specific source and PDF. The first download caches both in `.paper-cache/<id>/` for offline use.

**If the source is unavailable**, the runner reports the skipped comparisons with the manuscript, the spectrum tables and the barrier tables. The remaining 29 commands still run. An empty identifier disables downloads.

**With the combined paper and supplements ZIP**, extract the full archive and open the [offline reader](section5/Start-here.html) in a browser. The equation links use the included PDF. No software setup or network connection is required.

**With the standalone repository**, to use your own PDF keep `main.pdf` beside `main.tex`. Run `python fetch_paper.py --paper path/to/main.tex` or use the same option with the numerical runner. Omit the option for automatic lookup. This prepares `.paper-cache/main.pdf`. Open the [offline reader](section5/Start-here.html) locally in a browser with MathML support. GitHub’s web preview cannot access the local PDF.

### What is compared with the manuscript

Use `reproduce.py` for the full comparison. For example, it refits both
neighboring flux sectors and checks the sign of each vacuum energy as well
as their difference. It pairs each barrier response with its operator,
sector and suppression scale, and each Hessian component with its mode and field.

The comparisons cover selected claims in the supplied `main.tex`. They
distinguish values rounded to the printed precision from bounds that must
hold in the stated direction. Comparing a stated EFT assumption to the
input used in a calculation establishes consistency. The assumption still
needs its physical justification.

The checker reads labeled displays, tables and specific passages directly
from the source. It does not expand arbitrary TeX macros. If the notation or
wording changes, a comparison may stop and identify the expression to review.
Run `python -m unittest discover -s tests` to exercise the comparisons
on correct and deliberately incorrect examples.

The offline reader verifier checks an existing reader PDF before any refresh.
A missing copy is populated on first use. If verification reports a stale PDF,
check which manuscript you selected before refreshing it with `fetch_paper.py`.

## What the calculations establish

| Result | Scope |
| --- | --- |
| §§2–4, reference solution | Seven lengths, three shears and a wall amplitude give eleven positive directions of the static Hessian. The three shift-protected angles can remain flat. The tabulated coordinate Hessian requires a kinetic metric to infer physical masses. |
| §5.1, [local stability](Stability12/README.md) | The bounds apply to a projected static potential at a fixed reference cutoff of 0.12/ℓ₁₁ under the specified action and field assumptions. The [cutoff comparison](section5/cutoff/even_u/Reader.md) tests the least positive curvature over a finite range in a common normalization. Extrapolation to arbitrary momenta is outside this calculation. |
| §§5.2–5.5 and Appendices B–C, [energy well](section5/README.md) | The corrected minimum is conditional on the [EFT assumptions](section5/Assumptions.md). These include the matched wall response, stable OM5 profiles without additional light modes and quantitative estimates of short-wave stiffness and mixing. The [profile analysis](section5/Additional-modes.md) treats the warp constraint, charged modes and kinetic energy separately. |
| §5.6, [volume barrier](VolumeBarrier/README.md) | The lowest barrier in the reference potential is about 1.0155 times the minimum energy at fixed flux. The operator calculations measure its sensitivity. A decay rate or lifetime would require additional dynamics. |
| Appendices A and F, [wall and flux sector](section5/Sector.md) | The [flux construction](section5/Exact.md) states the global inputs. The [Lean project](appendix-f/README.md) checks specified wall gauge-field statements under their hypotheses. The EFT estimates remain physical inputs. |

The preliminary particle-physics examples in §6 use other bundles and flux choices. Their model data and spectra are outside this repository.

### Reusing the minimum

For gradient and Hessian tests, use the **Unrounded fit for reuse** line at the matching winding cutoff in [spectrum-output.txt](section5/spectrum-output.txt), or refit the stationary point. The rounded lengths in §4 give the energy to the displayed precision but can leave a large gradient along stiff directions. The [§5.1 trial point](Stability12/README.md) has its own normalization, cutoff and residual-force calculation.

### Interpreting the error estimates

The [energy comparison](section5/Methods.md) uses parts per million of the magnitude of the leading Casimir energy at the current mean fields. At the reference minimum, 279 ppm of this scale is about 28% of the net vacuum energy. The 405 ppm allowance is a sufficient energy tolerance for the finite well. Derivatives, motion and kinetic positivity require separate checks.

The [joint sensitivity test](section5/Assumptions.md) raises the eight interaction rows and local contributions to averaged couplings by 10%. The propagation factor rises from 1.80 to 1.98 and the displacement factor from 1.34 to 1.36. The [additional tests](section5/Sensitivity.md) vary the short-wave restoring costs, kinetic losses and displacement separately. Taking the displacement factor to 1.474 together with the increased interactions puts the sufficient displacement bounds outside the tested region. That comparison is inconclusive about stability.

## Individual calculations

Run these commands from the repository root. Replace `path/to/main.tex` with the source path printed by `python fetch_paper.py` or the location of your local copy.

| Calculation | Entry point | Comparison |
| --- | --- | --- |
| Homogeneous potential and spectrum | `python section5/check_spectrum.py --convergence --paper path/to/main.tex` | Compares both printed Hessian tables and checks two winding-sum splittings. |
| Physical scales and wrapped-area curvature | `python section5/physical_scales.py` and `python section5/wrapped_area_test.py` | [Scales](section5/scales-output.txt) and [curvature](section5/area-output.txt). |
| Figures 2 and 4 | `python section5/plot_source_profiles.py --output ../plots` and `python section5/plot_energy_well.py --output ../plots` | The runner compares five [reference CSVs](section5/figure-data/). Figures 1 and 3 are schematics supplied with the paper. |
| §5.1, residual forces and Hessian | `python Stability12/code/check.py` and `python section5/cutoff/even_u/run.py` | [Field conventions](Stability12/notes/Fields.md), [stability derivation](Stability12/Review.pdf) and [cutoff bounds](section5/cutoff/even_u/Reader.md). |
| §§5.2–5.5, energy and response | `(cd section5 && python run_checks.py)` and `python section5/check_sensitivity.py` | The 26 grouped checks use the [EFT input table](section5/EFT-inputs.csv) and the stated classical bounds. The arguments `well` and `classical` select examples. The second command tests additional variations. |
| §5.5, neighboring fluxes | `python section5/check_flux_steps.py` | Refits the eleven fields at two winding splittings, tests stationarity and curvature, and compares the reference energies and spacings. Corrections in neighboring sectors require their own estimates. |
| §5.6, barrier and operator dependence | `python VolumeBarrier/LowestBarrier/check_escape.py`, `python VolumeBarrier/check_lower_orders.py` and `python VolumeBarrier/check_barrier.py` | [Barrier guide](VolumeBarrier/README.md) and [survey](VolumeBarrier/survey/README.md). |
| Appendix D, boundary variation | `python section5/check_endpoint.py` | Symbolic checks of the endpoint signs and magnetic stress. |

The [complementary classical calculation](section5/independent/reader12/section.md) checks the localized profiles across the homogeneous well. Several calculations share inputs and routines. For example, the spectrum and barrier calculations use the same classical potential, and the cutoff and profile calculations share winding and projection routines. Agreement on shared code is a consistency check.

## Appendix F

Install Git and elan. The first setup needs network access. The toolchain selects Lean 4.35.0 and the Lake manifest pins mathlib.

```sh
cd appendix-f
python check_root_traces.py
lake exe cache get
lake build CheckBundle WallLevelChecks
for module in CheckBundle WallInvariantForms WallTraceReduction GenericWallBackground
do
    lake env lean "$module.lean"
done
```

The four files print 13 axiom reports. See the [Appendix F guide](appendix-f/README.md) for the statements and physical inputs.

## Checking the files and reader

From the repository root, use `sha256sum -c SHA256SUMS` or `shasum -a 256 -c SHA256SUMS`. The manifest excludes the editable arXiv ID, generated caches and the manuscript. Run `python -m unittest discover -s tests` for offline tests of manuscript lookup, the flux solver, coverage of the well and the reader inventory.

```sh
python -m pip install -r reader-requirements.txt
python tools/verify_reader.py --paper path/to/main.tex
```

Omit `--paper` for automatic lookup. The verifier checks the embedded files, internal links, file names cited in the paper and printed equation numbers against the selected manuscript. To rebuild the HTML from the Section 5 sources listed in `SHA256SUMS`, run `python tools/build_reader.py`. With a local TeX build, `python tools/sync_equations.py path/to/main.aux` also checks the equation labels and PDF destinations. Keep the AUX and PDF from that build together.
