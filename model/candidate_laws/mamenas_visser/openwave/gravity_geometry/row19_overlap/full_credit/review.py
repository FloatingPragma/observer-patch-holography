"""Replay every observer assay, numerical enclosure, compact receipt and local theorem."""

import os
from pathlib import Path
import subprocess
import sys
from time import perf_counter

here = Path(__file__).resolve().parent
env = dict(
    os.environ,
    OPENBLAS_NUM_THREADS="1",
    VECLIB_MAXIMUM_THREADS="1",
    PYTHONDONTWRITEBYTECODE="1",
)
for name in [
    "experiment.py",
    "one_copy.py",
    "audit.py",
    "dilation.py",
    "native_clock.py",
    "formation_marker.py",
    "headline.py",
    "check_lean.py",
]:
    start = perf_counter()
    subprocess.run(
        [sys.executable, "-B", str(here / name)], env=env, cwd=here, check=True
    )
    print(f"{name} verified in {perf_counter() - start:.1f} s", flush=True)
