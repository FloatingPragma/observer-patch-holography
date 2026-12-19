"""Audit charge transfers in the twenty delivered Unison Arc comparisons."""
import argparse
import json
from pathlib import Path

from .... import charge_modes as cm
from . import archive, charge_orbit


def campaign(root):
    root = Path(root)
    rows = {}
    witness = None
    for level, seed in archive.RUNS:
        key = f"L{level}-{seed}"
        info, tape, _, _, pin = archive.delivered(root, level, seed)
        rows[key] = dict(pin=pin, counts=cm.tally(info, tape))
        if key == "L0-1801":
            witness = charge_orbit.compare(info)
    counts = [v["counts"] for v in rows.values()]
    return dict(records=rows, pooled=cm.pool(counts), alternative=witness)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("archive")
    args = parser.parse_args()
    print(json.dumps(campaign(args.archive), indent=2, allow_nan=False))
