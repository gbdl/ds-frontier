# Lean modules and equations in the paper

The documentation in these modules cites the LaTeX labels of the paired paper.

These links help readers locate the formulas. For the scope and inputs of the wall gauge field proofs, see Appendix F and [the project guide](appendix-f/README.md). In particular, arithmetic based on the EFT estimates assumes the physical inputs to those estimates.

| Source file | Subject | Current paper |
|---|---|---|
| [Homogeneous.lean](appendix-f/OM5/Homogeneous.lean) | Casimir prefactor | [(2.42)](.paper-cache/main.pdf#page=21 "eq:CasDensityDerivation") |
| [Winding.lean](appendix-f/OM5/Winding.lean) | Winding vectors | [(2.43)](.paper-cache/main.pdf#page=21 "eq:images") |
| [Homogeneous.lean](appendix-f/OM5/Homogeneous.lean) | Weyl factor, flux sector and inner energy used in `referenceEnergy` | [(4.7)](.paper-cache/main.pdf#page=32 "eq:reference-Einstein"), [(4.10)](.paper-cache/main.pdf#page=32 "eq:all-six-fluxes"), [(4.15)](.paper-cache/main.pdf#page=33 "eq:meanfluxsquares") |
| [Homogeneous.lean](appendix-f/OM5/Homogeneous.lean) | Terms depending on the wall scalar b. Taking their difference at b and at zero gives `wilson_difference`. | [(4.15)](.paper-cache/main.pdf#page=33 "eq:meanfluxsquares") |
| [Estimates.lean](appendix-f/OM5/Estimates.lean) | Comparison of energies before and after imposing the warp constraint | [(C.2a)](.paper-cache/main.pdf#page=90 "eq:eftwarpcomparison") |
| [Estimates.lean](appendix-f/OM5/Estimates.lean) | Short-wave displacements | [(C.15)](.paper-cache/main.pdf#page=98 "eq:eftshortwavedisplacements") |
| [Estimates.lean](appendix-f/OM5/Estimates.lean) | Short-wave energy and assumed inverse stiffness (preceding text) | [(C.18)](.paper-cache/main.pdf#page=99 "eq:eftshortenergy") |
| [Estimates.lean](appendix-f/OM5/Estimates.lean) | Couplings between longer and shorter waves | [(C.19)](.paper-cache/main.pdf#page=99 "eq:eftlongshort") |
| [Estimates.lean](appendix-f/OM5/Estimates.lean) | Curvatures and mixing after eliminating shorter waves | [(C.20)](.paper-cache/main.pdf#page=100 "eq:eftreducedcosts") |
| [Estimates.lean](appendix-f/OM5/Estimates.lean) | Lower bound on the quadratic cost | [(C.21)](.paper-cache/main.pdf#page=100 "eq:eftreducedpositive") |
| [Estimates.lean](appendix-f/OM5/Estimates.lean) | Long-wave forces | [(C.22)](.paper-cache/main.pdf#page=100 "eq:eftlongforces") |
| [Estimates.lean](appendix-f/OM5/Estimates.lean) | Long-wave displacement limits | [(C.23)](.paper-cache/main.pdf#page=100 "eq:eftlongdisplacements") |
| [Estimates.lean](appendix-f/OM5/Estimates.lean) | Energy decrease and increase | [(C.24)](.paper-cache/main.pdf#page=101 "eq:eftlongenergy") |
| [Estimates.lean](appendix-f/OM5/Estimates.lean) | Total energy allowance | [(C.32)](.paper-cache/main.pdf#page=104 "eq:eftappendixsum") |
| [Overlap.lean](appendix-f/OM5/Overlap.lean) and [OverlapPeriodic.lean](appendix-f/OM5/OverlapPeriodic.lean) | Warp-gradient estimate | [(5.37)](.paper-cache/main.pdf#page=54 "eq:warp-gradient-estimate") |

The [auxiliary quadratic lemmas](appendix-f/OM5/AdmissibleProfiles.lean) `extended_neutral_gap` and `omitted_drop` use a cost coefficient of 0.103 for specified inputs. They do not establish the joint bound in [(C.29)](.paper-cache/main.pdf#page=103 "eq:eftextendedcost"). That bound uses both wavelength bands in each sector and gives a coefficient of 0.030. See the [joint calculation](section5/Additional-modes.md) for its EFT inputs and numerical checks.
