"""Reading notes for the standard run. No numerical calculation uses these strings.

Each entry starts with a unique output prefix. Insert the notes before
that line, keeping the original numbers, order within arrays and units.
Check every prefix so renamed results cannot silently lose their notes.
"""
LABELS = {
    "C": "Calculated here",
    "P": "Model input or derived bound",
    "E": "Estimated by EFT",
    "R": "Reserved as an allowance",
}

MEANING = {
    "C": "Evaluate a formula or inequality with the stated inputs. A computed bound need not be attained.",
    "P": "Use the model data, a result from another calculation or a stated analytic estimate. The source identifies the input.",
    "E": "Use matching or power counting to estimate an interaction. The guide explains the adverse choices and what remains a judgment.",
    "R": "Set aside room in a comparison. The allowance is neither a predicted correction nor a threshold for instability.",
}

NOTES = {
    "check_two_loop": [],
    "check_boundary": [],
    "check_sector": [],
    "check_exact_flux": [],
    "check_joint_estimates": [],
    "check_short_packets": [],
    "check_off_shell": [],
    "check_classical_action": [],
    "check_eft_scales": [],
    "check_minimum": [
        [
            "Representatives",
            "P Part 2 and §4 fix the flux sector. L_REF and D_REF in check_minimum.py set the coordinates and energy units.",
            "C fit and hessian evaluate the homogeneous potential and its first two derivatives. These are the 11 homogeneous directions."
        ]
    ],
    "check_finite_well": [
        [
            "Winding representatives",
            "R Part 2 reports the tested allowance in local D units on the existence grid. The two endpoint shifts can have opposite signs.",
            "C reference_basis, the winding tail and the Taylor bounds test the whole region. Compare the Wilson cost with 810 ppm."
        ],
        [
            "Corrected minimum",
            "E Use the 279 ppm estimate from Table 3 at each geometry. The later checks give the budget.",
            "C Test the lower energy throughout the well and the upper energy at the central trial. Convert to H using the four-dimensional Einstein equation."
        ]
    ],
    "check_geometry": [
        [
            "Charged polarization",
            "P Charged wall field in part 8 gives the analytic orbital, spin and stress estimates used in charged_floor.",
            "C Minimize the lower estimate over spin fractions and geometry slabs."
        ],
        [
            "Including estimated",
            "E Charged wall field. Estimate the two interaction losses on the same projected wave, including adverse mixing.",
            "C Subtract the largest eigenvalue of the combined loss from the classical bound on the full wave."
        ],
        [
            "|P0|/sqrt",
            "C Part 2 bounds each ratio over 80 slabs. Values in parentheses are rounded outward for later use."
        ]
    ],
    "check_warp_overlap": [
        [
            "Reference Hessian",
            "P Part 2 supplies the region. Part 3 uses the periodic Poisson solution with radius 16.",
            "C Bound the full excursion of h and the overlap, including the change to K*. Round the overlap up to 0.039."
        ]
    ],
    "check_flux_square": [
        [
            "RMS bounds",
            "P Part 3 uses check_warp_overlap.py for the geometry and Poisson bounds.",
            "C profile_bounds adds upper estimates of omitted harmonics and the Bianchi correction. The energy ratio here is relative to the mean square."
        ]
    ],
    "check_classical_remainder": [
        [
            "Trial cylinder",
            "P Part 2 defines the region. Part 3 uses profile_bounds in check_flux_square.py.",
            "C Divide the bulk and wall bounds by a lower bound on local D and add their magnitudes."
        ],
        [
            "PASS:",
            "R Table 3 keeps 0.30 ppm. Compare the sum above and the regulator tests in check_source_profiles.py."
        ]
    ],
    "check_source_profiles": [
        [
            "One-sided",
            "C Part 3 repeats the classical energy test across regulator radii and peak densities. The charge and tension are fixed."
        ]
    ],
    "check_toy": [
        [
            "Exact energy",
            "C Part 4 compares the exact toy minimum with the force and stiffness bound for the same deformation."
        ]
    ],
    "check_classical_forces": [
        [
            "1. Uniform",
            "C Part 4 sharpens the part 3 Poisson bound for the force. In each comparison the number on the right is the adopted upper limit."
        ],
        [
            "2. Analytic",
            "P Part 2, check_geometry.py, supplies the energy ratios. Classical.md notes 2–4 and check_classical_action.py give the frame, pressure and induced-flux estimates. The script uses those coefficients.",
            "C Contract the estimates with the profiles. Round the joint bulk–warp and wall bounds up to 0.20 and 0.07, respectively."
        ]
    ],
    "check_stiffness": [
        [
            "Bianchi estimates",
            "P Parts 3–4 supply the Poisson bounds and the two linearized Bianchi inequalities.",
            "C Part 5 solves those inequalities in bianchi_rows and bounds the two losses at the matched fields."
        ],
        [
            "Through-motion",
            "P Part 5, check_motion.py, tests the 0.0285 loss against the change of the quadratic cost in the displacement range.",
            "R Keep 0.004 for smaller wall stress and Einstein normalization terms.",
            "C Subtract all four losses from 1. Part 4 supplies 0.157 for the bulk-only example."
        ],
        [
            "Leading wall",
            "P Part 5 and check_stiffness.py give the shear, second flux variation and initial mixing estimates. check_motion.py tests the changes from motion.",
            "C Round the cost down for the wall (0.847) and warp magnitude (1.484), and the mixing up (0.014)."
        ]
    ],
    "check_motion": [
        [
            "Widths 0.0137",
            "P Classical.md notes 2–5 explain the bounds on field amplitudes, induced flux and changes of frame used in envelope.",
            "C Differentiate the bounding function at two widths. Take block norms and compare with the caps used in check_stiffness.py."
        ],
        [
            "Long-short coupling norms, fraction 1.",
            "P Part 7 explains the initial overlap estimates in check_motion.py and the fraction 0.37 used along the long displacement.",
            "C Combine those overlaps with the allowed change. The full and averaged couplings serve different tests."
        ]
    ],
    "check_loop_ingredients": [
        [
            "Leading short-cycle",
            "P Parts 2–3 supply the geometry and the long x profile.",
            "C Part 6 checks representative winding, polarization and infrared terms. The signed change at the fit is only one part of the bulk row."
        ]
    ],
    "wall_recipe": [
        [
            "Allow displaced-profile insertions: True",
            "P Part 6 gives the probe weights in wall_recipe.py, including coherent addition of normal harmonics.",
            "C Integrate the leading wall estimates with and without profile insertions. Compare the larger result with the 23 ppm EFT estimate."
        ]
    ],
    "check_sources": [
        [
            "HW leading",
            "P Classical.md note 6 gives the matching argument for the HW phase. check_wall_pressure.py computes the wall derivatives.",
            "E Part 6 uses h₇ = 128 in Planck units, from a wall scale of 0.50, and takes magnitudes before cancellation.",
            "C Evaluate the leading HW contribution per invariant and the density of waves that can probe a plane."
        ],
        [
            "Estimated OM5",
            "E Part 6 allows flux and tidal amplitudes to grow by factors 4 and 9 with local coefficients 10 and 24.",
            "C Insert these estimates in the quadratic loss. The 0.026 stiffness allowance exceeds the amplified example."
        ]
    ],
    "force_and_stiffness_inputs": [
        [
            "Higher loops:",
            "E Part 6 assumes ordinary local coefficients. Using scales of 0.50 on the wall and 0.75 in the bulk, in inverse Planck lengths, weakens UV suppression.",
            "C Add the two estimated sets of higher-loop contributions and illustrate the momentum dependence."
        ],
        [
            "These are EFT",
            "E Physical.md and part 6 explain each row of Tables 3–4. Energy, slope and stiffness need separate estimates. All losses enter with adverse signs.",
            "E Local HW. check_sources.py gives about 6.39 ppm per leading invariant. Two leading invariants add to less than 13 ppm in magnitude. Allow 25 for all terms.",
            "E OM5. Subtract the isolated field and allow a response to the weak incident tide. The 4 ppm is a matching estimate. check_sources.py tests a derivative, not that energy.",
            "E Wall loop. wall_recipe.py gives about 8.12 ppm with profile insertions. Use 23 to include other images, local terms and mixed propagation.",
            "E Bulk loop. Allow about 19 for lengths, 20 for spin and sources, 49 for reflection and wall interactions. Round up to 90. check_loop_ingredients.py tests the leading term.",
            "E Higher loops. Add 35 for diagrams with wall lines and 34 for bulk diagrams without cancellation. Individual estimates and derivative roundings use power counting.",
            "E Local operators. The lower UV scales enlarge unknown short-distance terms. The choice of 11 ppm still requires a coefficient estimate.",
            "E Low momenta. Include the long proper-time tails of both loops once, beyond the 90 and 23. The wall test in check_loop_ingredients.py covers only part of this row.",
            "R Part 6 sets aside 1 ppm and small derivative allowances for residual normalization and smaller effects."
        ],
        [
            "Combined EFT",
            "C Sum the adopted rows. The 230 ppm includes 7 for low momenta and excludes the classical 0.30."
        ]
    ],
    "check_relaxation": [
        [
            "Short displacement",
            "P Parts 4–6 supply 0.20 and 0.07, the classical costs, the couplings from check_motion.py and Table 4. Part 7 gives the tested ranges and leading short costs.",
            "E Part 7 increases short displacements by 34% and inverse stiffness by 80% for omitted interactions, including repeated wall scattering. These are separate estimates.",
            "C Solve the comparison for motion in both bands. Keep the larger magnitude of the downward and upward energy bounds."
        ],
        [
            "Matched +",
            "P Final comparison. Add 0.30 to the 230 ppm sum in force_and_stiffness_inputs.py and take out 7 to count it once below. Use the short and long bounds in part 7.",
            "R Part 8.4 keeps 1.50 ppm for all additional modes. check_extra_modes.py tests the neutral contribution. Part 2 tests the allowance for the whole well.",
            "C Add magnitudes, round up once for the total and subtract from the tested well allowance."
        ]
    ],
    "check_extra_modes": [
        [
            "Momentum lower",
            "P Part 2 supplies the region and the bounds on D from check_geometry.py. Note A gives the operator estimates for classical waves.",
            "C Note A and note B. extra_mode_inputs.py checks gaps, source overlaps and classical costs. Use smaller costs and larger couplings in part 8.2."
        ],
        [
            "Illustrative OM5",
            "E Note C allows enhanced incident fields (factors 5 and 11), local couplings 12 and 24 and an indirect wall response.",
            "R Keep another 0.020 for matching in the OM5 stiffness estimate.",
            "C The amplified example plus the reserve fits inside 0.088."
        ],
        [
            "Odd wall image",
            "C Note D. odd_wall and force_checks in extra_mode_inputs.py test paths reversing a conserved label and long propagation. The exponential example uses an assumed action."
        ],
        [
            "These test individual",
            "E Note D. Use 0.23 for other neutral waves and 0.71 for root 12. The 0.23 exceeds the short estimate 0.18 and the leading long path is exponentially suppressed. Long propagation can drive root 12 without the fibre gap. Even the peak estimate 0.518 plus the short estimate 0.046 leaves room for interactions."
        ],
        [
            "1. Added sector",
            "P Notes A and B check the classical scale of the entries.",
            "E Part 8.2 assumes short costs 0.28 on the original sector and 0.765/1.82, 0.890/1.64 on the added bulk and wall. Apply the bulk estimates also to negative warp curvature.",
            "C Use both bands simultaneously in each sector. Keep 0.110 and 0.115."
        ],
        [
            "2. Losses",
            "E Note C allows joint changes L, B and H from symmetry breaking and from the displacement. These hold in the same norms throughout the tested region.",
            "C Part 8.3 bounds each loss on both bands, then takes the most adverse mixing. This gives the joint neutral comparison in Appendix C."
        ],
        [
            "3. Force",
            "E The residual force acts on added fields only. Note D allows 0.71 on root 12 and 0.23 on the rest.",
            "C Part 8.4 uses the signed joint stiffness to bound motion of all profiles and integrates force times displacement."
        ],
        [
            "Retain 1.50",
            "R Table 3 reserves 1.50 ppm once. The computed neutral shift is far smaller. Unbroken charge forbids a perturbative force on the charged sector."
        ],
        [
            "Scaling both",
            "C Note E. Vary the force limits alone to test the displacement margin."
        ],
        [
            "Long-wave kinetic",
            "E Kinetic energy. Allow a normalized trace correction of 0.12 and a long-wave loss of 0.16. The short diagonal is 0.91 − 0.43 − 0.14 = 0.34. Eliminating short velocities deducts 0.31²/0.34 from the long diagonal.",
            "C Minimize the trace comparison and check the remaining kinetic coefficient."
        ]
    ]
}

def tagged(row):
    label, note = row.split(" ", 1)
    return f"[{LABELS[label]}] {note}"


def annotate(script, output):
    result = []
    pending = set(note[0] for note in NOTES[script])
    for line in output.splitlines():
        for prefix, *notes in NOTES[script]:
            if line.startswith(prefix):
                pending.remove(prefix)
                result.extend(tagged(note) for note in notes)
        result.append(line)
    if pending:
        raise ValueError(f"Missing output in {script}: {sorted(pending)}")
    return result

