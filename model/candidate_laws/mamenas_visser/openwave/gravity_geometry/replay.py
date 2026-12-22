"""Replay the Mamenas–Visser gravity and geometry instruments. --full-usb checks every byte and detector pair."""

import argparse
import os
import subprocess
import sys
from common import HERE, USB, RER, verify_inputs

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--full-usb", action="store_true")
opts = ap.parse_args()
env = dict(
    os.environ,
    MV_ARCHIVE=str(USB),
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    VECLIB_MAXIMUM_THREADS="1",
    PYTHONDONTWRITEBYTECODE="1",
)


def run(path, *args):
    subprocess.run(
        [sys.executable, "-B", str(path), *map(str, args)],
        cwd=HERE,
        env=env,
        check=True,
    )


verify_inputs()
for name in (
    "archive_records",
    "spatial",
    "deep_archive",
    "radar",
    "overlap",
    "material",
    "release",
    "geometry",
    "astronomy",
    "interval_check",
    "regional_readout",
    "regional_completion",
    "agreement_equilibrium",
    "native_spectra",
    "heralded_balance",
    "weak_release",
    "transported_probe",
    "clock_transfer",
    "horizon_records",
    "galaxy_requirement",
    "expansion_shape",
    "audit_receipts",
    "check_lean",
):
    run(HERE / (name + ".py"))
run(HERE / "make_figure.py", "--check")
if opts.full_usb:
    run(RER / "model/experiments/mamenas_visser_formation/reader.py", USB, "--verify")
    run(HERE / "recount_usb.py")
print("All Mamenas–Visser gravity replays passed.")
