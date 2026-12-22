"""Verify the staged author sources and run the decay-record comparisons."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import runpy
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full",
        action="store_true",
        help="Reacquire the native and independent measurement banks",
    )
    args = parser.parse_args()
    packet = Path(__file__).resolve().parent
    author = packet.parents[2]
    for line in (packet / "SHA256SUMS").read_text().splitlines():
        expected, name = line.split("  ", 1)
        if sha256((packet / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Packet digest differs for {name}")
    custody = json.loads((packet / "PROVENANCE.json").read_bytes())
    for name, binding in custody["snapshot_files"].items():
        # Replay the frozen explanatory notes while checking every live numerical input.
        source = packet / "snapshot" if name.endswith(".md") else author
        if sha256((source / name).read_bytes()).hexdigest() != binding["sha256"]:
            raise ValueError(f"Candidate source digest differs for {name}")
    runpy.run_path(str(packet / "headline.py"), run_name="__main__")
    if args.full:
        prefix = "model.candidate_laws.interval_echo.openwave."
        env = os.environ | dict.fromkeys(
            ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"), "1"
        )
        for module in (
            "row_20_electric.guard_echo.short.measure",
            "row_20_electric.guard_echo.short.mode_waves",
            "row_20_electric.guard_echo.short.far",
            "row_09_neutral.critical_emission.charge_current.measure",
            "row_09_neutral.critical_emission.charge_current.compact",
            "row_09_neutral.passive_signed_release.measure",
            "row_09_neutral.passive_signed_release.short_echo_audit",
        ):
            subprocess.run(
                [
                    author / ".venv/bin/python",
                    "-B",
                    "-W",
                    "error",
                    "-m",
                    prefix + module,
                ],
                cwd=author,
                env=env,
                check=True,
            )


if __name__ == "__main__":
    main()
