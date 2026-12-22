"""Replay the native laboratory, or independently reduce its included receipts without the USB."""

import argparse
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--portable",
        action="store_true",
        help="Use included full detector records and census receipts.",
    )
    args = cli.parse_args()
    jobs = (
        []
        if args.portable
        else [
            "acquire.py",
            "wide_board.py",
            "formation_emitters.py",
            "long_signal.py",
            "local_ruler.py",
            "full_board_check.py",
            "deep_cut.py",
        ]
    )
    jobs += [
        "time_translation.py",
        "cap_meter.py",
        "analyze.py",
        "collar_timing.py",
        "independent_probe.py",
        "audit.py",
        "check_lean.py",
    ]
    for job in jobs:
        arguments = ["--acquire"] if job == "independent_probe.py" else []
        subprocess.run(
            [sys.executable, "-B", job, *arguments],
            cwd=HERE,
            env={
                **os.environ,
                "OPENBLAS_NUM_THREADS": "1",
                "OMP_NUM_THREADS": "1",
                "VECLIB_MAXIMUM_THREADS": "1",
            },
            check=True,
        )
