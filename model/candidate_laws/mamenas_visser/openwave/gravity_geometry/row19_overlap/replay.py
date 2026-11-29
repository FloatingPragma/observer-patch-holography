"""Verify every OW-19 receipt and typecheck the physical implications."""

from pathlib import Path
import os
import subprocess
import sys

here = Path(__file__).resolve().parent
env = dict(
    os.environ,
    PYTHONDONTWRITEBYTECODE="1",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    VECLIB_MAXIMUM_THREADS="1",
)
for study in (
    "work",
    "recovery",
    "all_signs",
    "intervals",
    "formation",
    "primary",
    "spectral_cap",
    "cap_clocks",
    "public_recovery",
    "overlap_family",
    "audit",
    "check_proof",
):
    subprocess.run(
        [sys.executable, "-B", str(here / (study + ".py"))],
        cwd=here,
        env=env,
        check=True,
    )
print("OW-19 overlap replay verified")
