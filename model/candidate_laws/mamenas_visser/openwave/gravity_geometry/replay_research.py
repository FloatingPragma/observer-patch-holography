"""Verify the Mamenas–Visser gravity, cosmology and related wave experiments from RER."""

import argparse
from pathlib import Path
import subprocess
import sys
import os

from common import HERE, RER


def run(directory: Path, *arguments: str):
    print(directory.relative_to(RER), *arguments, flush=True)
    subprocess.run(
        [sys.executable, "-B", *arguments],
        cwd=directory,
        check=True,
        env={
            **os.environ,
            "OPENBLAS_NUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
        },
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument(
        "--portable",
        action="store_true",
        help="Use the included records and RER datasets without a formation disk.",
    )
    mode.add_argument(
        "--full-usb",
        action="store_true",
        help="Also hash all original formation files and recount all USB detector pairs.",
    )
    args = cli.parse_args()
    if args.portable:
        # Use only the registered bytes shipped with this packet, even when
        # a different formation disk happens to be mounted on the host.
        os.environ["MV_ARCHIVE"] = str(
            HERE / "row26_stationarity/interior_balance/level_zero_input"
        )
        run(HERE, "check_paper_chain.py")
        run(HERE / "row26_stationarity/interior_balance", "replay.py")
        run(HERE / "row27_metric/live_ruler", "replay.py")
        run(HERE / "row28_level", "posterior.py")
        run(HERE / "row28_level/repair_stopping", "check_lean.py")
        run(HERE / "expansion_history", "replay.py", "--portable")
    else:
        if "MV_ARCHIVE" in os.environ:
            os.environ["MV_ARCHIVE"] = str(
                Path(os.environ["MV_ARCHIVE"]).expanduser().resolve()
            )
        run(HERE, "replay.py", *(["--full-usb"] if args.full_usb else []))
        run(HERE, "replay_four_rows.py")
    run(HERE / "native_signal", "replay.py", *(["--portable"] if args.portable else []))
    run(HERE / "row19_overlap/astronomical_identification", "review.py")
    for row in (
        "row_21",
        "row_21.radar_frames",
        "row_29",
        "row_29.maxwell_modes",
        "row_30",
        "row_30.phase_shell",
    ):
        run(
            RER,
            "-W",
            "error",
            "-m",
            f"model.candidate_laws.mamenas_visser.openwave.{row}",
            "--check",
        )
    print(
        "Verified the recorded Einstein premises, four row packets, astronomical comparisons and adjacent wave results.",
        flush=True,
    )


if __name__ == "__main__":
    main()
