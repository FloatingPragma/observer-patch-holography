"""Reproduce the four Mamenas–Visser gravity and geometry row experiments."""

import argparse
import os
from pathlib import Path
import subprocess
import sys

from common import HERE, RER, USB, verify_inputs


def run(cwd: Path, *args: str):
    env = {
        **os.environ,
        "MV_ARCHIVE": str(USB),
        "PYTHONDONTWRITEBYTECODE": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "OMP_NUM_THREADS": "1",
        "VECLIB_MAXIMUM_THREADS": "1",
    }
    subprocess.run([sys.executable, "-B", *args], cwd=cwd, env=env, check=True)


def baseline():
    run(HERE, "check_paper_chain.py")
    run(
        RER,
        "-m",
        "model.candidate_laws.interval_echo_published_records.spherical_dust.clock_pairs.regions",
    )
    print(
        "Reproduced the published spherical-dust benchmark on its original construction. Its clock records are a comparison for the finite theorems.",
        flush=True,
    )

    for directory, programs in (
        ("row19_overlap", ("replay.py",)),
        (
            "spatial_stationarity",
            ("measure.py", "all_histories.py", "certify.py", "check_lean.py"),
        ),
        ("row26_stationarity", ("run.py", "audit.py", "check_lean.py")),
        ("row28_level", ("analyze.py", "check_lean.py")),
        (
            "row27_metric",
            ("run.py", "ruler.py", "focal.py", "certify.py", "check_lean.py"),
        ),
        (
            "row26_stationarity/refined_geometry",
            (
                "run_shell.py",
                "first_variation.py",
                "check_receipts.py",
                "check_lean.py",
            ),
        ),
        ("row28_level/intrinsic", ("pricing.py", "records.py", "check_lean.py")),
        (
            "row26_stationarity/boundary_transmission",
            ("transmission.py", "weighted.py", "audit.py", "check_lean.py"),
        ),
        ("row28_level/observer_comparisons", ("replay.py",)),
        ("spectral_duration", ("replay.py",)),
    ):
        for program in programs:
            run(HERE / directory, program)

    run(HERE, "matched_observers.py")
    run(HERE / "row28_level", "posterior.py")
    print(
        "Reproduced the four baseline row experiments and their finite proofs.",
        flush=True,
    )


def supplements():
    for directory, programs in (
        ("row26_stationarity/interior_balance", ("replay.py",)),
        ("row27_metric/live_ruler", ("replay.py",)),
        (
            "row28_level/repair_stopping",
            ("experiment.py", "all_receipts.py", "check_lean.py"),
        ),
        ("expansion_history", ("replay.py",)),
    ):
        for program in programs:
            run(HERE / directory, program)
    print(
        "Reproduced interior balance, the live ruler, local repair stopping and the multi-epoch instruments.",
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--baseline-only",
        action="store_true",
        help="Run the original four row experiments.",
    )
    group.add_argument(
        "--supplements-only",
        action="store_true",
        help="Run the later instrument and premise tests.",
    )
    options = parser.parse_args()
    verify_inputs()
    if not options.supplements_only:
        baseline()
    if not options.baseline_only:
        supplements()


if __name__ == "__main__":
    main()
