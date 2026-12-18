# A scalar stability check through 0.062 in eleven-dimensional Planck units

**Result.** The projected warp equation and the physical equations have a nearby de Sitter stationary point. The potential has positive curvature in all the active scalar directions of this finite calculation. Field-strength-preserving physical axions remain flat. The sources stay localized. The quantum energy is the same leading homogeneous Einstein-frame Casimir function throughout.

## Run it

From `section5/cutoff/` run

```sh
python3 -m pip install python-flint==0.9.0
python3 bound062/run.py
python3 bound062/identities.py
python3 xy_fibre/projection.py
python3 xy_fibre/verify.py
```

The first command after installation recomputes the winding sum and its tail. Adding `--cached` uses the enclosed moments. For the separate label inventory run `python3 scope062/scope.py --cached`. The scope script counts labels. Use `bound062/run.py` for the combined stability test. Compare with [result.txt](result.txt). The assertions use Arb intervals. Printed decimals are rounded. The optional sign tests in identities.py use ordinary floating point.

## Three checks

1. **Find the point in the x,y family.** Include the twelve active means and every allowed x,y harmonic in the 36 polarizations up to the new cutoff. Use the [x,y existence and Hessian test](../xy_fibre/Reader.md). The new neutral modes carry a nonzero fibre label or are odd under a half-period translation in u or v. The action on the cover has no term linear in them at *any* configuration of the x,y family. Their values and their additional warp amplitudes can all be zero at the stationary point. This also removes the Hessian blocks coupling these sectors. The other wall generators have their own positive quadratic form by the [wall and magnetic projection test](../xy_fibre/Sectors.md), with the refinement in [wall062.py](../scope062/wall062.py).
2. **Test all new mixtures at once.** Give the external warp a trial response that keeps the eleven-dimensional volume element fixed as the internal metric varies. Let x, y and z denote the rms sizes of the metric gradient, independent four-form change and wall-potential gradient, divided respectively by √8, 2 and 2. In these units the coefficient of the squared displacement, with the common positive factor Q/I² removed, is bounded below by the quadratic form
   ```
       [  0.561      −0.0395     −0.000005 ]
       [ −0.0395      0.919      −0.000003 ]
       [ −0.000005   −0.000003    0.799    ] .
   ```
   Every diagonal minus the absolute off-diagonal entries in its row exceeds **0.52**. Thus any mixture costs at least 0.52(x²+y²+z²). The corresponding second derivative has a factor of two. The three rows compare whole fields, including millions of waves with different momenta. [Bounds.md](Bounds.md) derives the entries. [bound.py](bound.py) evaluates them.
3. **Impose the warp constraint.** The additional independent log-warp amplitude p has a coefficient below −0.82 times its squared gradient norm in the same energy units. Stationarity in p therefore adds a positive semidefinite correction to the physical Hessian already bounded in step 2. No warp eigenfunctions or dense Hessian need to be computed.

The background warp, trial response and independent residual warp all enter this procedure. The negative directions belong to the constrained variation. A separate positive electric square handles a massive external three-form in its scalar description.

## What happens as we raise the cutoff?

In the specified field units the smallest **active** curvature is between **0.016377 and 0.016385** at each of the eight tested cutoffs from 1% through 6.2%. The maximum variation consistent with these bounds is less than 0.05%. This statement uses a two-sided estimate from the symmetry of the wall Wilson amplitude in [lowest.py](lowest.py). It concerns the least eigenvalue of the finite Hessian, as distinct from the conservative lower bounds on each sector. The new-sector lower bound becomes less sharp as more harmonics fit inside the cutoff. There is no extrapolation to an infinite tower.

## Scope and inspection

The cutoff uses the unwarped reference momenta and gauge-fixed polarizations. At an oscillator boundary we allow a few adjacent levels to implement transversality. Positivity applies also to a smaller transverse space. The scalar norms, choice of coordinates for the dual scalar, exact angular shifts and projected constraints are specified in [Bounds.md](Bounds.md). These curvatures are neither canonical masses nor bounds on the full EFT with omitted modes allowed to relax. The core prescription, fixed flux branch and lack of additional localized couplings are assumptions. The kinetic sign and corrections beyond this calculation remain separate EFT questions.

First check the field slice and symmetries in Bounds.md, then the curvature variation, wall transgression and warp sign. The arithmetic tests presuppose these analytic steps. The x,y fields and estimates are in [Fields.md](../xy_fibre/Fields.md) and [Estimates.md](../xy_fibre/Estimates.md). The [bundle calculation](../xy_fibre/Projection.md) explains the only potentially dangerous charged polarization. The simplest code entry points are run.py, bound.py and lowest.py. The comparison uses no force or stiffness caps from §5 or Appendix C of the manuscript.
