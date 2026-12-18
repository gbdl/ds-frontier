# Crossing the first even normal harmonic

The localized two-derivative scalar check passes with a common reference cutoff of 0.0675/ℓ₁₁. It also passes on both sides of 4π/Z and at 0.064, 0.065 and 0.066. The leading Einstein-frame Casimir approximation, fixed flux branch, symmetric charge and tension regulators, and reference gauge prescription are unchanged.

## What changes physically?

The matched solution already depends on z. Here the independent fields can develop additional Fourier components with n_z=±2. They can feel the wall, mix with the x,y variables and move the minimum. The nonflat homogeneous wall Wilson amplitude β and its H gauge profiles are odd under a common sign reversal. The new bulk amplitudes are even. So the lightest sector feels the z response through the displaced background. At fixed background there is no direct quadratic mixing of that sector with the new bulk wave.

The smallest positive Hessian eigenvalue in the stated field norm is between **0.01637989 and 0.01638141** at all 14 test points from 1% to 6.75%. The difference between any two is less than 0.00000152, or **0.0093%**. The two points denoted z− and z+ have identical x,y disks. Only the pure normal wave is added to the family with nonzero forces. This isolates the threshold in the comparison. The intervals bound the change and give no sign or point estimate. Flat physical angles are excluded. The result is in potential units and does not measure canonical masses. The new normal profiles use the same gradient units as the x,y profiles.

## Three steps to reproduce

1. Add the full even z band to the homogeneous and x,y family, including the warp. Bound the joint displacement using the force and restoring curvature. Recheck the physical and warp Hessian signs on the whole trial region.
2. Check the other sectors with the three-by-three inequality in `bound062/Bounds.md` and the separate wall test. Their forces still vanish by symmetry. A negative independent warp Hessian ensures that imposing the projected constraint can only increase the lower bound obtained with the trial warp response.
3. Use the two-by-two comparison for β and all its profile couplings. The upper bound is the curvature along β itself. This step gives the narrow interval above.

From `section5/cutoff/` run

```sh
python3 -m pip install python-flint==0.9.0
python3 even_z/run.py
python3 even_z/symbol.py
python3 bound062/identities.py
python3 xy_fibre/projection.py
```

The default recomputes the winding sum. Add `--cached` to run.py to reuse the enclosed moments. [result.txt](result.txt) shows the full run. Numerical assertions on the bounds use Arb intervals. Symbol tests use exact integer and rational arithmetic. The separate gravity regression tests use numerical quadrature. The final table reports enclosures, so differences between printed endpoints have no interpretation as small measured eigenvalue shifts.

The [changes to the proof](Changes.md) include the field variations and the new force at the wall. The [6.2% proof](../bound062/Bounds.md) gives the unforced-sector estimates, the treatment of the dual scalar, units, and the β comparison. The [local action](../xy_fibre/Fields.md) and [power-series estimates](../xy_fibre/Estimates.md) give the forced-sector proof. In the x,y calculation the multiplicities printed as “KK, physical (+12), warp” refer to the x,y family. The even z band is listed separately as covering wavevectors. None of these numbers is a count of all charged and neutral scalars.

This is a finite variational calculation. Stationarity, including the warp equation, is tested within that space. No estimates of masses or convergence outside the tested range are implied. The kinetic sign, additional microscopic interactions, profile-dependent quantum corrections and adjustment of omitted modes remain EFT questions.
