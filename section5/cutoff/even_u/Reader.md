# Crossing the even u threshold with the wall free to move

The smallest **positive** curvature of the constrained scalar potential changes by less than **74 parts per million** as the reference momentum cutoff goes from 6.75% to 6.8% of 1/ℓ₁₁. The same bound applies immediately across the first even u wave that can move the background. The uniform spread from 1% through 18.3% is less than **78 parts per million**. These are bounds on the absolute change, relative to either eigenvalue. We do not resolve its sign or infer a limiting eigenvalue.

| Reference cutoff in units of 1/ℓ₁₁ | Lower bound | Upper bound |
|---|---:|---:|
| 0.0675 to 0.068, including the two isolated crossings | 0.016380044 | 0.016381252 |
| 0.12 | 0.016380038 | 0.016381257 |
| 0.01 to 0.183 | 0.016380010 | 0.016381280 |

Each cutoff has its **own** joint stationary point. The matched fields already resolve the localized sources. The additional bulk, wall and warp amplitudes have combined gradient norm below 1.044×10⁻⁷. The twelve active means move by less than 2.47×10⁻⁶ in the auxiliary coordinates used to locate the stationary point. The normalization of the final Hessian is given below. The change of either end of a numerical enclosure is **not a measurement** of the eigenvalue shift.

## Three checks

1. **Let the fields move.** Use the force and the two restoring curvatures to enclose a joint minimum in the physical variables and maximum in the independent warp. This solves the projected warp equation together with the physical stationarity equations. On the wall the Cartan connection along V can move. The H profiles and the nonflat Wilson amplitude β reverse sign together, so both vanish at the local stationary point. They remain independent fluctuations.
2. **Separate the other sectors.** Use symmetry to identify the modes with no force or mixing with this background block. Test their bulk, flux and wall Hessian with a three-by-three matrix, including the metric trace response in the warp. Test the complementary wall generators separately. Verify negative curvature for the remaining independent warp. Eliminating it adds a positive semidefinite Schur correction.
3. **Bracket the lightest curvature.** Use the β diagonal for an upper bound. For a lower bound allow every H wave to mix with β. The smaller eigenvalue of a two-by-two matrix bounds the entire sector below. At each stationary point this mixing can lower the curvature below the β diagonal by less than 4.1×10⁻⁸. The wider interval in the table includes uncertainty in the readjusted background.

The test at the largest cutoff can also be used at every smaller cutoff in the range. Restrict the force bounds and quadratic inequalities to the smaller space and apply the existence test there afresh. This does not require the stationary points or the Hessians at different cutoffs to coincide.

## Reproduce

With Python 3.12, from the `section5/cutoff/` directory, run

```sh
python3 -m pip install python-flint==0.9.0
python3 even_u/run.py
python3 even_u/symbol.py
python3 bound062/identities.py
python3 xy_fibre/projection.py
```

The default recomputes all 1,557,006 winding representatives and bounds the omitted tail. Use `--cached` on run.py for a quick check with supplied winding intervals. The [recorded output](result.txt) includes a diagnostic at 0.184 followed by the table of successful runs. The diagnostic deliberately tests the limits of the estimates. It makes no claim of stability or instability there. The printed decimals are for orientation. The inequalities that support the table above are asserted on Arb intervals. The symbol and wall projection tests use exact arithmetic. The separate gravity regression uses numerical quadrature. A reader must also check the [analytic inequalities and variations](Changes.md).

## What is being tested?

The energy is the two-derivative, localized, fixed-flux potential with the same homogeneous Einstein-frame Casimir term. Cutoffs refer to the homogeneous reference coframe. Magnetic oscillator groups meeting the cutoff can be kept together. The full matched profile is present at every cutoff. Charge and tension use identical translated regulators with the radial and density bounds in [the source prescription](../xy_fibre/Reader.md). There is no averaging of the sources in the energy. This test uses the stated field content and reference gauge, with the flat Wilson angle chosen at zero.

Use ordinary Euclidean units for the eleven means of [Fields.md](../xy_fibre/Fields.md), append its normalized exact-flux coordinate, and use the gradient units there for the neutral profiles, extended to five derivative directions. Use [Bounds.md §7](../bound062/Bounds.md) for the remaining sectors and the shifted electric dual. These curvatures depend on the field norm. They are not canonically normalized mass squares. Angles preserving field strengths have zero curvature in this approximation. Gauge and eaten variables are removed. No claim concerns additional localized degrees of freedom or a potential for the flat angles.

Section 5.1 uses a cutoff of 0.12. It already includes the even u,v,z bands and is close to the momentum split used in the detailed EFT analysis. The extension to 0.183 tests the sensitivity of this particular classical truncation. Microscopic matching, higher derivatives, inhomogeneous quantum stress and feedback from independent omitted modes remain separate EFT questions.
