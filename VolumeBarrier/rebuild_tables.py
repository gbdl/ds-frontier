"""Regenerate the survey from source. The destination must be a new directory."""

import argparse
import csv
import math
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def env(root):
    e = os.environ.copy()
    e.pop("PYTHONSAFEPATH", None)
    e.update(
        PYTHONDONTWRITEBYTECODE="1",
        PYTHONUTF8="1",
        PYTHONPATH=os.pathsep.join(map(str, [root / "survey", root])),
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        NUMEXPR_NUM_THREADS="1",
        PYTHONUNBUFFERED="1",
    )
    return e


def copy_sources(root, source=HERE):
    # No numerical CSV, cache, transcript or rendered PDF is a starting input.
    # The authored notes and TeX contain tables used as comparison targets.
    files = [
        p
        for p in source.rglob("*")
        if p.is_file()
        and not any(x.startswith(".") for x in p.relative_to(source).parts)
        and (
            p.suffix in (".py", ".md", ".tex")
            or p.name in ("chart.txt", "scales371.txt")
        )
    ]
    root.mkdir()
    for path in files:
        dest = root / path.relative_to(source)
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, dest)


def compare(a, b):
    """Labels and missing entries must agree. Allow tiny integration and solver differences."""
    files = sorted(a.glob("*.csv"))
    if not list(b.glob("*.csv")):
        print("No reference CSVs supplied. The convergence and paper checks still run.")
        return
    assert {p.name for p in files} == {p.name for p in b.glob("*.csv")}
    count = 0
    worst = (0.0, "")
    for path in files:
        with path.open(newline="") as f, (b / path.name).open(newline="") as g:
            x, y = csv.reader(f), csv.reader(g)
            header = next(x)
            assert header == next(y)
            for i, (r, t) in enumerate(zip(x, y, strict=True), 2):
                assert len(r) == len(t) == len(header)
                for key, u, v in zip(header, r, t):
                    loc = f"{path.name}, row {i}, {key}"
                    try:
                        left, right = float(u), float(v)
                    except ValueError:
                        assert u == v, (loc, u, v)
                        continue
                    assert math.isfinite(left) and math.isfinite(right), (loc, u, v)
                    delta = (
                        0.0
                        if left == right
                        else abs(left - right) / max(abs(left), abs(right))
                    )
                    assert delta < 3e-6, (loc, u, v)
                    worst = max(worst, (delta, loc))
                    count += 1
    print(
        "Compared",
        count,
        "numeric cells and all labels and blanks. Largest relative difference",
        *worst,
    )


def regenerate_readers(root, run):
    survey = root / "survey"
    # Keep only the authored introduction, closing notes and TeX preamble.
    # The renderers must supply the complete numerical tables afresh.
    md, tex = survey / "Operators.md", root / "paper-section/main.tex"
    old_md, old_tex = md.read_text(encoding="utf-8"), tex.read_text(encoding="utf-8")
    opening = "## Reading the numbers"
    closing = "## Write out the indices"
    assert old_md.count(opening) == old_md.count(closing) == 1
    md.write_text(
        old_md.split(opening)[0]
        + opening
        + "\n\n"
        + closing
        + old_md.split(closing)[1],
        encoding="utf-8",
    )
    tex.write_text(old_tex.split(r"\begin{document}")[0], encoding="utf-8")
    run("render_values.py")
    run("print_values.py")
    assert md.read_text(encoding="utf-8") == old_md, "Markdown table changed"
    assert tex.read_text(encoding="utf-8") == old_tex, "TeX table changed"


def rebuild(root, jobs=3, reference=HERE):
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise RuntimeError("Run with Python assertions enabled.")
    survey = root / "survey"
    if list(survey.glob("*.csv")) or list(survey.glob("*.log")):
        raise ValueError(
            "A clean run needs a new directory without survey tables or logs."
        )

    def run(cmd):
        print(f"Running {cmd}", flush=True)
        name = {
            "verify_classification.py": "classification-check",
            "verify_operator_values.py --saved": "operator-check",
        }.get(cmd, cmd.replace(".py", "").replace(" ", "-"))
        path = survey / (name + ".log")
        with path.open("wb") as out:
            result = subprocess.run(
                [sys.executable, "-B", *cmd.split()],
                cwd=survey,
                env=env(root),
                stdout=out,
            )
        print(path.read_text(encoding="utf-8"), flush=True)
        result.check_returncode()

    # These three producers write disjoint tables. Wait for all three before
    # checking the operator reader, which also needs both screen tables.
    commands = [
        "reproduce.py",
        "verify_classification.py",
        "verify_operator_values.py --generate-only",
    ]
    print("Starting with zero survey tables and zero saved survey logs.", flush=True)
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(run, commands))
    regenerate_readers(root, run)
    run("verify_operator_values.py --saved")
    assert len(list(survey.glob("*.csv"))) == 19
    compare(survey, reference / "survey")
    print("Regenerated all 19 survey tables. Both reader tables match.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--jobs", type=int, choices=(1, 2, 3), default=3)
    args = parser.parse_args()
    dest = args.directory.resolve()
    if dest.is_relative_to(HERE):
        parser.error("Choose a new directory outside the package.")
    copy_sources(dest)
    rebuild(dest, args.jobs)
    print("Use the regenerated inputs in", dest)
