"""Recompute the entries. Run python -B reproduce.py in the survey directory."""

import os, sys, subprocess
from pathlib import Path

here = Path(__file__).resolve().parent
for name in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[name] = "1"


def go(args, log):
    print("running", *args, flush=True)
    with open(here / log, "w") as f:
        subprocess.run([sys.executable, "-B"] + args, cwd=here, stdout=f, check=True)


if not __debug__:
    raise SystemExit("Enable assertions.")
if sys.argv[1:]:
    raise SystemExit("Run reproduce.py without arguments.")
for cut in ("1450", "2200"):
    go(["survey.py", cut], "screen" + cut + ".log")
go(["qa.py"], "qa.log")
print((here / "qa.log").read_text())
