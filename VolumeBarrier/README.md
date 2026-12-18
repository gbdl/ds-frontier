# How higher dimension operators change the volume barrier

Consider all continuous paths at fixed flux from the minimum $m$ of the reference potential to a point of lower energy. The lowest barrier among these paths is
$$
 B_0=V_{\rm ref}(s)-V_{\rm ref}(m)\simeq 1.0155\,V_{\rm ref}(m).
$$
The saddle $s$ lies toward larger volume. The [derivation](LowestBarrier/Calculation.md) explains why allowing all the mean fields to vary together cannot lower this barrier. We then follow the same two stationary points as we vary individual Wilson coefficients.

For the choice of operators, start with [Which corrections enter the volume barrier?](LowerOrders.md). It explains why the smooth bulk starts with four powers of curvature, why two powers occur on the wall, and how an interaction can have a small direct effect yet change the reflection of a winding wave. It also shows which coefficients are fixed before we vary any unknowns.

## Reproduce §5.6

Run the following commands from the `VolumeBarrier` directory with Python 3.12. Install the tested dependencies with `python -m pip install -r requirements.txt`. The finite bulk check uses python-flint. Leave assertions enabled. All checks run offline.

| Question | Command | Details |
|---|---|---|
| Where is the saddle along the path of increasing volume? | `python3 -B survey/saddle_location.py` | [Fields at the two extrema](survey/Saddle.md) |
| Why is this the lowest barrier over all paths at fixed flux? | `python3 -B LowestBarrier/check_escape.py` | [Argument and results](LowestBarrier/README.md) · [Derivation](LowestBarrier/Calculation.md) · [Output](LowestBarrier/expected.txt) |
| Does the comparison hold with a different cylinder and a longer winding sum? | `python3 -B LowestBarrier/check_escape.py --cross-check` | [Second run](LowestBarrier/cross-check.txt) |
| How do the four-, six- and eight-derivative wall terms compare? | `python3 -B check_lower_orders.py` | [Derivation](LowerOrders.md) · [Output](lower-orders-output.txt). Add `--saved` to skip recomputing the wall integrals. |
| How much does each of the other examples change the barrier? | `python3 -B check_barrier.py` | [Output](expected.txt). The code uses the saved localized integrals. Instructions for regenerating them are below. |
| What is the finite bulk change at unit coefficient? | `python3 -B check_finite_bulk.py` | [High precision result](finite-bulk-output.txt) and independent quadratic check |
| At what coefficient do the minimum and saddle merge? | `python3 -B check_mergers.py` | [Output](merger-output.txt) |

All energies use the same four-dimensional Einstein frame. The image cutoffs in the code are lengths in an auxiliary lattice used to truncate the numerical sum. They are independent of the ultraviolet scales in the action.

### Further relaxation near the localized sources

In the two examples in §5.6, $E_{\mathrm{saved}}$ is the net decrease in the four-dimensional Einstein-frame potential, including the cost of readjusting the surrounding fields. For the OM5 example we take the energy saved per unit proper volume to be approximately constant between the two extrema, keeping the isolated OM5 tension fixed. For the HW wall we take it to be proportional to the wall magnetic energy density.

Use the [lengths at the two extrema](survey/Saddle.md), evaluated at fixed flux with the shape relaxed. Write $r_L=L(s)/L(m)$ for each length and $R=\operatorname{Vol}_7(s)/\operatorname{Vol}_7(m)=2.1944953$. The wrapped volume and the Einstein-frame rescaling give
$$
\frac{E_{\mathrm{saved}}^{\mathrm{OM5}}(s)}{E_{\mathrm{saved}}^{\mathrm{OM5}}(m)}=\frac{r_F r_W}{R^2}\simeq0.2491,\qquad
\frac{E_{\mathrm{saved}}^{\mathrm{HW}}(s)}{E_{\mathrm{saved}}^{\mathrm{HW}}(m)}=\frac{1}{R\,r_Z(r_X r_U)^2}\simeq0.2072 .
$$
The factor $(r_X r_U)^{-2}$ comes from the magnetic energy density. [check_barrier.py](check_barrier.py) checks both ratios from the lengths it prints. To first order, stationarity gives $\delta V_{\min}=-E_{\mathrm{saved}}(m)$ and $\delta B=E_{\mathrm{saved}}(m)-E_{\mathrm{saved}}(s)$. Thus the rise in the barrier is about 75% or 79% of the fall in the vacuum energy, respectively. The ratios depend on the assumed moduli dependence and do not determine the size of either correction. The bounds in §5.5 do not rely on a rise in the barrier.

### Three precision checks

* **The height of the barrier.** `check_barrier.py` uses image cutoff 2200 for the operator comparison and gives $B_0/V_{\min}=1.01547265$. For the more accurate enclosure and the path argument use the two `LowestBarrier` runs. A separate resummation in the §4 supplement gives 1.01551010. Both numbers round to 1.0155. Keep the same cutoff at both endpoints in each comparison.
* **A finite unit coefficient.** The slope uses the unperturbed endpoints. For the finite change we solve for both endpoints again. In double precision the smooth bulk shift disappears when we subtract the two barriers. `check_finite_bulk.py` uses 115 decimal digits, $b=0$ by symmetry, and the same finite winding set at $c=0$ and $1$. It prints $a/M_{\rm UV}$ and the two insertions in barrier units. The finite fractional change is $-1.02240577\times10^{-31}$. Its difference from the slope is about $4.63\times10^{-63}$. As a check, stationarity gives a displacement $-cH^{-1}\nabla U$ at either endpoint, with $H$ the unperturbed Hessian there. Substituting gives the quadratic energy change $-c^2\nabla U^T H^{-1}\nabla U/2$. The saddle value minus the minimum value gives the same tiny difference in barrier units. This comparison measures nonlinearity within the fixed sum. It does not estimate the accuracy of the EFT.
* **Wall signs.** `check_barrier.py` gives the finite result for $c_w=1$ and the linear response in both action and phase conventions. A positive unit coefficient of the seventh power in the phase corresponds to $c_w=-1/2$. The phase term at the formal wall merger is printed by `check_mergers.py`.

## Where the minimum disappears

[check_mergers.py](check_mergers.py) follows the minimum and saddle separately while increasing one coefficient in the action convention of §5.6. At their meeting point the ten length and shear derivatives vanish. Minimizing locally over the nine directions at fixed log volume leaves a vanishing second derivative in log volume. The code verifies the transverse signs, including the independent wall amplitude, and checks the nonzero cubic and the response of the slope to the coefficient along the null direction. These last two checks determine on which side of the merger the pair exists.

At the paper scales the smooth bulk curvature example gives about $+2.36\times10^{31}$ and the wall winding example about $+3.69\times10^4$. These numbers refer to extrapolating the potential with just the displayed insertion. They do not set a common cutoff for the theory. The two winding truncations and the barrier as the extrema approach each other are recorded in [merger-output.txt](merger-output.txt).

## Trace each entry

| Paper calculation | Derivation and numerical source |
|---|---|
| Stationary points and smooth bulk terms | [Reference potential](check_minimum.py), [numerical coordinates](model.py), [extrema](response.py), [contractions](survey/local_terms.py) |
| Direct curvature and flux terms at four, six and eight derivatives | [Calculation at both endpoints](check_lower_orders.py), [stored integrals](survey/paired-2200-12.csv) |
| Reflection at each order and the 1.475% reduction from the matched cubic phase | [Calculation and conventions](LowerOrders.md), [repeated insertions](survey/repeats.py), [two independent winding calculations](check_lower_orders.py) |
| Direct wall terms | [Intrinsic fields](survey/full_wall.py), [integration](survey/classify.py), [endpoint integrals](survey/static-2200-12.csv) |
| Paired curvature and flux term $Q=Q_2$ | [Derivative calculation](survey/paired.py), [separate terms](survey/paired-2200-12.csv), [other completions](survey/Wall-combination.md) |
| Direct wall estimates for three or more factors | [Reduction and norms](survey/Classification.md), [endpoint estimates](survey/envelopes-2200-10.csv) |
| Regular OM5 tidal field | The plane row with product RR and no derivatives in the [full table](survey/catalogue-2200-9.csv). Add the norm estimates at the two ends. |
| Change in reflection and Casimir energy | [Proper-time derivation](winding/Casimir-in-proper-time.md), [heat kernel and independent phase check](winding/winding_heat.py) |
| Finite changes to the barrier, volume and second derivative | The function `follow` in [check_barrier.py](check_barrier.py) solves again for both stationary points. It checks the gradients and Hessian signs. In coordinates with log-volume gradient $v$ and Hessian $H$, minimizing over shape gives the log-volume second derivative $1/(v^T H^{-1}v)$. |

The detailed survey normally sets the suppression scale to the inverse eleven-dimensional Planck length. Multiply its slope by $0.75^{-p}$ in the bulk or $0.50^{-p}$ on the wall for the last column in the paper. Multiply a coefficient giving a specified change by the reciprocal factor. The phase change is $-2c_w(p_n/M_{\rm UV})^7$ for the displayed action. The sign and factor of two matter when comparing to a coefficient defined in the phase.

## Rebuild the localized integrals and check convergence

From this directory run

```sh
python -B rebuild_tables.py ../new-integrals
cd ../new-integrals
python -B check_barrier.py
```

Choose a new directory outside the package. The first command starts without numerical tables, logs or winding caches. It runs both screens, the localized integrals and the operator survey. It checks convergence and identities, regenerates the Markdown and TeX lookup tables and compares every field in all 19 CSVs when the originals are present. Text, column order and blanks must agree. For numeric cells the allowed difference is less than 3 parts per million of the larger absolute value, with zero matching zero. The separate paper tests check the quoted rounding. Use `--jobs 1` to run the three groups sequentially. From the repository root, run `python reproduce.py --from-scratch ../new-run` to include the manuscript comparisons.

For a manual rebuild, work in a spare copy. The two screen tables must exist before the checks that use them. Starting in `VolumeBarrier`, run

```sh
cd survey
python -B survey.py 1450
python -B survey.py 2200
python -B qa.py
python -B verify_classification.py
python -B verify_operator_values.py
python -B render_values.py
python -B print_values.py
cd ..
python -B winding/winding_heat.py
python -B check_barrier.py
```

In `survey`, `python -B reproduce.py` does the first three Python steps. `verify_operator_values.py --saved` checks the supplied tables. See [the numerical guide](survey/Value-checks.md). The exploratory screen truncates the rapidly convergent insertion earlier than the paper comparison. An empty threshold means that the scan supplies no verified result there. In particular the ninth-order reflection has no verified merger in either run. The two mergers quoted in the paper are calculated separately.

## Interpretation

The [operator list](survey/Operators.md) groups 1,274 distributions of derivatives into 488 field products through dimension eight. It includes redundant expressions, examples whose coefficients are fixed by matching, and tests of individual terms that can be related by symmetry. See [the classification](survey/Classification.md), [the normalization guide](survey/Reading-the-numbers.md) and [the amplitude discussion](survey/Amplitudes.md). The [standalone TeX notes](paper-section/main.tex) give extended tables in Planck units. Their opening discussion is the technical companion to the shorter manuscript section.

A signed slope is the saddle correction minus the minimum correction, divided by the original barrier. A norm estimate instead adds magnitudes at the two ends. Combine symmetry-related terms with their actual weights. The intrinsic wall and ambient descriptions overlap.

The merger tests follow extrema of the reference potential plus one specified contribution. For the wall merger we retain one insertion in the winding sum. Separately, the lower-order comparison keeps up to three insertions of the matched cubic phase and checks its effect on the slope for the seventh-order term. Large coefficients and formal mergers in exploratory scans illustrate the scale of these individual terms. The stability argument for simultaneous variations, localized bulk fields, short distance matching and relaxation is in the paper and its other supplements.
