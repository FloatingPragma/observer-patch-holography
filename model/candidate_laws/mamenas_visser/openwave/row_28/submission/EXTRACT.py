"""Copy the hash-checked DESI projection and extract counted formation outcomes."""

import argparse
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "gravity_geometry/row28_level"


def extract():
    def read(name):
        return json.loads((SOURCE / name).read_bytes())

    grid = read("results.json")
    raw = read("repair_stopping/results.json")
    full = read("repair_stopping/all-receipts.json")
    levels = []
    for lvl in raw["levels"]:
        a = lvl["all"]
        local = lvl["raw"]["cut"]
        levels.append(
            dict(
                level=lvl["level"],
                edges=a["total_edges"],
                opposite=a["opposite_edges"],
                opposite_marked=a["opposite_and_active_edges"],
                four_signs_among_opposite=a["four_signs_among_opposite"],
                all_marks=a["all_active_edges"],
                reciprocal_errors=a["discordant_peer_receipts"],
                local_counts={
                    rule: {
                        what: [result["positive"], result["total"]]
                        for what, result in vals.items()
                    }
                    for rule, vals in local.items()
                },
            )
        )
    # The last-layer continuous price has its *own* canonical-pixel convention.
    src = grid["grid"]["source_branches"]
    primary = next(v for v in src["branches"] if v["branch"] == "RC_LOAD")
    intervals = [
        {
            k: t[k]
            for k in (
                "joint_coverage_at_least",
                "absolute_clock_interval",
                "first_clock_window_factor",
            )
        }
        for t in grid["sound_ruler_free_clock_comparison"]
    ]
    result = dict(
        pixel=grid["grid"]["calibration"]["pixel"],
        planck_length_m=grid["grid"]["calibration"]["ell_P_m"],
        clock_windows=intervals,
        formation_levels=levels,
        archive_manifest_sha256=raw["archive_manifest_sha256"],
        full_gateway_file_counts=full,
        price_branch=primary,
        price_pixel=src["source_pixel"],
    )
    return {
        "inputs.json": (json.dumps(result, indent=2) + "\n").encode(),
        "inputs-desi.txt.gz": (SOURCE / "bao-cmb-columns.txt.gz").read_bytes(),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--write",
        action="store_true",
        help="Explicitly create or replace compact copies",
    )
    write = cli.parse_args().write
    for name, blob in extract().items():
        if write:
            (HERE / name).write_bytes(blob)
        elif (HERE / name).read_bytes() != blob:
            raise SystemExit(f"Projection mismatch in {name}")
        print(name, hashlib.sha256(blob).hexdigest())
