"""Run the companion calculations in reading order. No data downloads."""

import argparse
import os
from pathlib import Path
import subprocess
import sys
import numpy
import scipy
from result_notes import LABELS, MEANING, annotate

GROUPS = {
    "well": (
        "How much can the homogeneous potential change while preserving the well?",
        ["check_sector", "check_exact_flux", "check_minimum", "check_finite_well", "check_geometry"],
    ),
    "matched": (
        "How accurate is the starting energy?",
        [
            "check_warp_overlap",
            "check_flux_square",
            "check_classical_remainder",
            "check_source_profiles",
        ],
    ),
    "classical": (
        "What drives the profiles and what resists motion?",
        ["check_toy", "check_classical_forces", "check_stiffness", "check_classical_action", "check_motion"],
    ),
    "eft": (
        "How large are representative loop and source terms?",
        ["check_loop_ingredients", "wall_recipe", "check_sources", "check_eft_scales", "check_two_loop", "check_boundary", "check_off_shell"],
    ),
    "result": (
        "What follows from the combined estimates?",
        ["force_and_stiffness_inputs", "check_relaxation", "check_short_packets", "check_extra_modes", "check_joint_estimates"],
    ),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "part", nargs="?", default="all", choices=["all", "modes", *GROUPS]
    )
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run without -O. The scripts use assertions.")
    here = Path(__file__).resolve().parent
    print(
        f"Python {sys.version.split()[0]}, NumPy {numpy.__version__}, SciPy {scipy.__version__}"
    )
    # The guide and this transcript distinguish calculations from their inputs.
    sys.stdout.reconfigure(encoding="utf-8")
    for code, label in LABELS.items():
        print(f"[{label}] {MEANING[code]}")
    total_lines = []
    count = 0
    groups = (
        GROUPS
        if args.part != "modes"
        else {
            "modes": (
                "What changes on adding the remaining modes?",
                ["check_geometry", "check_short_packets", "check_extra_modes"],
            )
        }
    )
    for name, (question, scripts) in groups.items():
        if args.part not in ("all", name):
            continue
        print("\n" + question, flush=True)
        for file in scripts:
            print("\n" + file + ".py", flush=True)
            env = dict(
                os.environ,
                OPENBLAS_NUM_THREADS="1",
                OMP_NUM_THREADS="1",
                VECLIB_MAXIMUM_THREADS="1",
            )
            result = subprocess.run(
                [sys.executable, "-E", "-B", "-X", "utf8", str(here / (file + ".py"))],
                cwd=here,
                env=env,
                stdout=subprocess.PIPE,
                encoding='utf-8',
            )
            if result.returncode:
                print(result.stdout, end="")
                result.check_returncode()
            lines = annotate(file, result.stdout)
            if file == "check_relaxation":
                # Show the sum only after the added-mode and kinetic checks.
                start = next(i for i, line in enumerate(lines)
                             if "] Final comparison." in line)
                total_lines = lines[start:]
                lines = lines[:start]
            print("\n".join(lines))
            count += 1
    if total_lines:
        print("\nTable 3 total from check_relaxation.py after the additional-mode tests")
        print("\n".join(total_lines))
    print(
        f"Passed {count} numerical checks. See Methods.md for the analytic and EFT inputs."
    )


if __name__ == "__main__":
    main()
