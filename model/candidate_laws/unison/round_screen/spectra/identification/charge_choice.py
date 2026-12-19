"""Audit charge transfers in the twenty delivered Unison Arc comparisons."""
import argparse
import json
from pathlib import Path

from .... import charge_modes as cm
from ... import receive
from . import archive, charge_orbit


def delivered(root, level, seed):
    """Keep the archive reader pinned by the three local clock receipts."""
    faces, tape, flux, hands, pin = archive.reports(root, level, seed)
    folder = Path(root) / "unforced" / pin["run"]
    info, _, first = receive.load(seed, folder=folder)
    if first["active_sha256"] != pin["active"] or info["faces"] != faces:
        raise ValueError("charge and clock readings have different deliveries")
    return info, tape, flux, hands, pin


def campaign(root):
    root = Path(root)
    rows = {}
    witness = None
    for level, seed in archive.RUNS:
        key = f"L{level}-{seed}"
        info, tape, _, _, pin = delivered(root, level, seed)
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
