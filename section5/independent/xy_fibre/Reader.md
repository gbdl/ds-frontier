# A localized scalar Hessian up to the neutral fibre threshold

**Every allowed nonzero x,y wave in the 36 polarizations passes**, including mixing and readjustment of twelve homogeneous scalars and of the retained warp. The estimate works for the whole disk at once. A separate bound covers the other wall gauge polarizations at the first three cutoffs. [Projection.md](Projection.md) derives the removal of the dangerous magnetic states from the twist-4 transition functions. Flat angles have zero curvature.

| Reference cutoff | Max x index | Max y index | Nonzero scalar profiles | Active scalars including 12 means | Warp coefficients |
|---|---:|---:|---:|---:|---:|
| First neutral vertical momentum | 3,296 | 16 | 1,515,348 | 1,515,360 | 42,093 |
| First unprojected Nil scalar level with fibre momentum | 3,296 | 16 | 1,515,492 | 1,515,504 | 42,097 |
| 16.25 k_y | 3,303 | 16 | 1,521,409 | 1,521,421 | 42,261 |
| 0.10/ℓ₁₁, x,y test only | 26,775 | 131 | 99,718,046 | 99,718,058 | 2,769,945 |

The table counts real scalar coefficients in the **36-polarization family only** and its active homogeneous sector. All four rows use x,y profiles only. The cutoff is set in the unwarped center metric, with k_y = 2π/Y₀ ≈ 0.00075917/ℓ₁₁. The first vertical momentum is 16.219009 k_y ≈ 0.0123130/ℓ₁₁. The next row adds the horizontal oscillator energy to its square. The third is a convenient rounded cutoff. The last row tests how far the same estimate reaches in this restricted sector. No row includes ordinary bulk waves carrying fibre momentum. No x,y wave lies exactly on the first boundary. For the other sectors see [Sectors.md](Sectors.md).

## Reproduce

Unpack the archive into a directory, change into it and run

```sh
python3 -m pip install python-flint==0.9.0
python3 check.py
python3 verify.py
```

[check.py](check.py) recomputes the winding sum and bounds its tail using Arb intervals. [projection.py](projection.py) runs automatically with the wall test and also runs on its own using only standard Python. To repeat the check with cached intervals, run `python winding.py` from this directory first, then `python check.py --cached`. [modes.py](modes.py) counts the projected coefficients two ways. [verify.py](verify.py) checks the two small momentum disks, the principal symbol by a polynomial identity, the wall duality and lift and the curvature identity using exact arithmetic. See [result.txt](result.txt) and [verify.txt](verify.txt). The printed decimals are for orientation. The assertions use enclosures. Check the analytic estimates and bundle inputs separately.

## The short argument

1. **Bound the displacement.** Write the first eleven means as φ = φ₀ + Rξ₁₁ and append the independent exact-flux scalar e to ξ₁₁ to get ξ. The extended change of units has norm below 8. Test the ball of radius 10⁻⁴ in ξ and the ball of radius 2.45×10⁻⁷ in the original gradient norm of the profiles including the warp. The homogeneous restoring curvature exceeds 0.98 and the force error including the center residual is below 1.36×10⁻⁵. The resulting displacements are below 1.4×10⁻⁵ in ξ and 2.3×10⁻⁷ in the joint gradient norm. Both are strictly inside the trial region.
2. **Bound every mixed physical variation.** At fixed independent warp perturbation p, put a = ‖δξ‖ and c = ‖δχ‖. Throughout the region the second variation is at least

       0.97 a² − 2 × 0.14 a c + 0.19 c².

   The c² term includes mixing between all retained wavevectors. Subtract 0.013 (64 a²+c²). Both diagonal coefficients stay positive and their product exceeds 0.14². Thus the active Hessian exceeds **0.013 times the identity** in (φ,e,χ) units.
3. **Impose the warp constraint.** The external metric already changes with the internal fields at fixed p. All retained p coefficients satisfy stationarity. The warp Hessian is below −2.9 times the identity. For q = (φ,e,χ), solving for the response of p gives F_qq + F_qp (−F_pp)⁻¹ F_pq. The second term is positive semidefinite.
4. **Add the other sectors.** At the chosen Cartan background the first derivatives and mixed Hessian entries into the other wall generators vanish. The separate covariant gradient bound in [wall.py](wall.py) is positive at the displaced point. Its units differ from the 0.013 bound. Field-strength-preserving angles are treated in [Sectors.md](Sectors.md).

For existence, the signed gradient (F_ξ,F_χ,−F_p) points strictly outward on the corresponding boundaries by the restoring-force checks. Subtract a positive multiple of it and project back onto the product of balls. Brouwer's theorem gives a fixed point. The strict signs exclude either boundary, so the gradient vanishes. The symmetric part of the signed Jacobian contains the positive active block and the positive reversed warp block. The warp cross terms cancel. Integration on a straight line gives uniqueness within the active region with flat angles fixed.

Each length shifts by less than 34 parts per million and each shear by less than 3×10⁻⁷. The energy exceeds 0.000999 in D_ref units. Simultaneous sign reversal leaves the H profiles and Wilson amplitude at zero. Half-translation in y leaves the neutral action invariant, so uniqueness sets all odd y bands to zero at stationarity. Even bands can move. Their combined rms displacement from the localized fit at the shifted means is below 6×10⁻¹⁰ in the component units of [Fields.md](Fields.md), by division by the minimum even transverse frequency 2X₀/Y₀.

## Assumptions and units

The calculation uses the two-derivative action and the leading homogeneous Casimir energy in Einstein frame. The floor measures potential curvature in D_ref units with a common fixed volume conversion removed, log lengths, shears, the rescaled exact-flux amplitude and gradient-normalized χ as in [Fields.md](Fields.md). A kinetic mass spectrum would require the kinetic matrix.

At every plane charge and tension have identical, translated, normalized distributions. At the center the common density is radial in a radius 7–16 ball in Planck units, with peak at most 63/8 times the uniform density. Its coordinate distribution stays fixed as the homogeneous geometry varies. The momentum disk, transverse polarization convention and background harmonic filter stay fixed locally. The five-coordinate source profile, induced tangential wall flux, normal transgression and endpoint term are included. Stationarity and the warp constraint are projected onto the retained variations. Core response beyond this prescription, extra wall operators, higher derivatives, profile-dependent quantum stress and feedback from independent omitted bulk profiles are outside the check.

[Fields.md](Fields.md) gives the action and variations. [Estimates.md](Estimates.md) derives the inequalities for the active family. [Sectors.md](Sectors.md) gives the scalar inventory, the separate wall estimate and its bundle data. The active bound needs no stiffness estimates from Appendix C or averaged-source Hessian entries.
