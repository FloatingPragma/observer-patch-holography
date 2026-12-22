"""Re-acquire all records, reduce the compact inputs independently, and check Lean."""

import os
from pathlib import Path
import subprocess
import sys
from time import perf_counter

here = Path(__file__).resolve().parent
env = {
    **os.environ,
    "OPENBLAS_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
    "PYTHONDONTWRITEBYTECODE": "1",
}
for name in (
    "laboratory.py",
    "gated_work.py",
    "radar.py",
    "headline.py",
    "check_lean.py",
):
    start = perf_counter()
    subprocess.run(
        [sys.executable, "-B", str(here / name)], cwd=here, env=env, check=True
    )
    print(f"{name} verified in {perf_counter() - start:.1f} s", flush=True)
