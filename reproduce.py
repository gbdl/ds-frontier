"""Run the numerical checks for the paper using the enclosed inputs."""

from pathlib import Path
import argparse, difflib, shutil, tempfile
import os
import subprocess
import sys

from fetch_paper import resolve_paper
from paper_reports import compare_reports

ROOT = Path(__file__).resolve().parent
# These programs import neighboring modules and use Python assertions.
if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
    raise SystemExit("Enable Python assertions and unset PYTHONOPTIMIZE.")
env = os.environ.copy()
env.pop("PYTHONSAFEPATH", None)
env.pop("PYTHONPATH", None)
env.update(
    PYTHONDONTWRITEBYTECODE="1",
    PYTHONUTF8="1",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    VECLIB_MAXIMUM_THREADS="1",
    MKL_NUM_THREADS="1",
)

# Each command can also be run by itself in the directory on the left.
checks = [
    ("section5", "wrapped_area_test.py", "area-output.txt"),
    ("section5", "physical_scales.py", "scales-output.txt"),
    ("Stability12", "code/check.py", "expected.txt"),
    ("section5", "cutoff/even_u/run.py", "cutoff/even_u/result.txt"),
    ("section5", "cutoff/even_u/symbol.py", "cutoff/even_u/symbol.txt"),
    ("section5", "cutoff/bound062/identities.py", "cutoff/bound062/identities.txt"),
    ("section5", "cutoff/xy_fibre/projection.py", None),
    ("section5", "run_checks.py", "example-output.txt"),
    ("section5", "check_sensitivity.py", None),
    ("section5", "check_two_loop.py --details", None),
    (".", "check_paper.py --paper arxiv/main.tex", "paper-check-output.txt"),
    ("VolumeBarrier", "survey/saddle_location.py", None),
    ("VolumeBarrier", "LowestBarrier/check_escape.py", "LowestBarrier/expected.txt"),
    (
        "VolumeBarrier",
        "LowestBarrier/check_escape.py --cross-check",
        "LowestBarrier/cross-check.txt",
    ),
    ("VolumeBarrier", "check_lower_orders.py", "lower-orders-output.txt"),
    ("VolumeBarrier", "check_barrier.py", "expected.txt"),
    ("VolumeBarrier", "check_mergers.py", "merger-output.txt"),
    ("VolumeBarrier", "check_lower_orders.py --saved", None),
    ("VolumeBarrier", "survey/verify_operator_values.py --saved", None),
    ("VolumeBarrier", "winding/winding_heat.py", None),
    ("section5/independent", "reader12/check.py", None),
    ("section5/independent", "even_u/symbol.py", None),
    ("section5/independent", "bound062/identities.py", None),
    (
        "section5",
        "check_spectrum.py --convergence --paper ../arxiv/main.tex",
        "spectrum-output.txt",
    ),
    ("section5", "check_flux_steps.py", None),
    ("section5", "plot_source_profiles.py --output ../plots", None),
    ("section5", "plot_energy_well.py --output ../plots", None),
    ("section5", "check_endpoint.py", "endpoint-output.txt"),
    ("VolumeBarrier", "check_finite_bulk.py", "finite-bulk-output.txt"),
    ("VolumeBarrier", "survey/qa.py", "survey/qa.log"),
]


def populate(work, clean, paper):
    # Copy a fixed set of input types. In particular, no cached winding
    # moments or previous transcripts are ever used to compute a bound.
    for name in ("Stability12", "section5", "VolumeBarrier"):
        if clean and name == "VolumeBarrier":
            continue
        for p in (ROOT / name).rglob("*"):
            if not p.is_file() or any(
                v.startswith(".") for v in p.relative_to(ROOT).parts
            ):
                continue
            if p.suffix not in (".py", ".md", ".tex") and p.name not in (
                "axes.txt",
                "scales371.txt",
                "chart.txt",
                "EFT-inputs.csv",
            ):
                if (
                    clean
                    or p.parent != ROOT / "VolumeBarrier/survey"
                    or p.suffix != ".csv"
                ):
                    continue
            dest = work / p.relative_to(ROOT)
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(p, dest)
    if paper is not None:
        (work / "arxiv").mkdir()
        shutil.copyfile(paper, work / "arxiv/main.tex")
    shutil.copyfile(ROOT / "check_paper.py", work / "check_paper.py")
    if clean:
        assert sorted(p.name for p in work.rglob("*.csv")) == ["EFT-inputs.csv"]
        assert not list(work.rglob("moments.json"))
        print(
            "Only starting CSV is the Appendix C input table. No cached winding moments.",
            flush=True,
        )


def run(work, args):
    clean = bool(args.from_scratch)
    paper = resolve_paper(ROOT, args.paper)
    tasks = list(checks)
    if paper is None:
        print("Warning: running without manuscript comparisons.", file=sys.stderr, flush=True)
        tasks = [
            (folder, command.split(" --paper ")[0], None if " --paper " in command else reference)
            for folder, command, reference in checks
            if not command.startswith("check_paper.py ")
        ]
    else:
        print("Comparing with", paper, flush=True)
    populate(work, clean, paper)
    for test in ("test_fit.py", "appendix-f/check_root_traces.py"):
        subprocess.run([sys.executable, "-B", str(ROOT / test)], cwd=ROOT, env=env, check=True)
    logs = work / "results"
    logs.mkdir()
    if clean:
        rebuild = [
            sys.executable,
            "-B",
            str(ROOT / "VolumeBarrier/rebuild_tables.py"),
            "--jobs",
            str(args.jobs),
            str(work / "VolumeBarrier"),
        ]
        # The standalone builder takes a new output path and uses exactly
        # the inputs in the distributed package. Use its whole output tree.
        subprocess.run(rebuild, env=env, cwd=work, check=True)
    reports = {}
    differences = []
    compared = 0
    for i, (folder, command, reference) in enumerate(tasks, 1):
        print(f"[{i}/{len(tasks)}] {folder}   python {command}", flush=True)
        name = f"{i:02d}-" + Path(command.split()[0]).stem
        path = logs / (name + ".txt")
        with path.open("wb") as out:
            result = subprocess.run(
                [sys.executable, "-B", *command.split()],
                cwd=work / folder,
                env=env,
                stdout=out,
            )
        actual = path.read_text(encoding="utf-8").splitlines()
        if result.returncode:
            print(*actual[-20:], sep="\n")
            raise SystemExit(f"Failed running {command} in {folder}. See {path}")
        reports[command] = actual
        if reference:
            compared += 1
            expected = (
                (ROOT / folder / reference).read_text(encoding="utf-8").splitlines()
            )
            if actual != expected:
                differences.append(reference)
                diff = list(
                    difflib.unified_diff(
                        expected, actual, fromfile=reference, tofile=name, lineterm=""
                    )
                )
                (logs / (name + ".diff")).write_text(
                    "\n".join(diff) + "\n", encoding="utf-8"
                )
                print(
                    "Transcript difference", reference, *diff[:9], sep="\n", flush=True
                )
    if paper is not None:
        from paper_displays import compare_displays

        tex = (work / "arxiv/main.tex").read_text(encoding="utf-8")
        compare_reports(tex, reports)
        displays = compare_displays(tex, reports)
        print(f"{len(displays)} further displays, three tables and both well grids "
              "agree with the manuscript.")
    # Compare points as numbers. PDF timestamps, fonts and rendering can vary.
    import numpy as np

    plots = work / "plots"
    ref = ROOT / "section5/figure-data"
    assert {p.name for p in plots.glob("*.csv")} == {
        p.name for p in ref.glob("*.csv")
    } and len(list(ref.glob("*.csv"))) == 5
    for p in ref.glob("*.csv"):
        q = plots / p.name
        assert q.read_text().splitlines()[0] == p.read_text().splitlines()[0]
        a, b = [np.loadtxt(x, delimiter=",", skiprows=1) for x in (p, q)]
        assert np.isfinite(b).all()
        np.testing.assert_allclose(b, a, rtol=2e-8, atol=2e-7, err_msg=p.name)
    assert all(
        (plots / f).stat().st_size > 0
        for f in ("energy-well.pdf", "source-profiles.pdf")
    )
    print("Both figures regenerated. All five numerical data files agree.")
    print(
        f"All {len(tasks)} commands completed. {compared-len(differences)}/{compared} comparison transcripts match line for line."
    )
    if paper is None:
        print("SKIPPED manuscript comparisons: paper values, spectrum tables and barrier tables.", flush=True)
    if differences:
        print(
            "Inspect differences, including platform and rounding effects.",
            *differences,
            sep="\n",
        )
        if args.strict:
            raise SystemExit("Strict transcript comparison failed.")
    if args.from_scratch or args.output:
        print("Results and plots are under", work)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    g = p.add_mutually_exclusive_group()
    g.add_argument(
        "--from-scratch",
        type=Path,
        metavar="NEW_DIR",
        help="Regenerate all survey tables first and retain the calculations.",
    )
    g.add_argument(
        "--output",
        type=Path,
        metavar="NEW_DIR",
        help="Use the supplied survey tables and keep all command outputs.",
    )
    p.add_argument(
        "--jobs",
        type=int,
        choices=(1, 2, 3),
        default=3,
        help="Maximum concurrent survey producers.",
    )
    p.add_argument(
        "--strict",
        action="store_true",
        help="Also require identical text in all comparison transcripts.",
    )
    p.add_argument("--paper", type=Path, metavar="TEX", help="Override the default ../arxiv/main.tex or arxiv-id.txt lookup.")
    args = p.parse_args()
    if args.paper is not None and not args.paper.is_file():
        p.error("The supplied --paper file does not exist.")
    dest = args.from_scratch or args.output
    if dest:
        dest = dest.resolve()
        if dest.is_relative_to(ROOT) or dest.exists():
            p.error("Choose a new directory outside the distribution.")
        dest.mkdir()
        run(dest, args)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            run(Path(tmp), args)
