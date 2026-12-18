"""Audit charge transfers in the twenty delivered Unison Arc comparisons."""
import argparse
import json
from pathlib import Path

from ... import receive
from .... import charge_modes as cm
from . import archive, charge_orbit


def campaign(root):
    root = Path(root)
    rows = {}
    witness = None
    for level, seed in archive.RUNS:
        key = f"L{level}-{seed}"
        _, tape, _, _, pin = archive.reports(root, level, seed)
        # Reopen only the active copy at the named receiver, using the
        # release, addresses and common digest checked by the archive reader.
        info, _, first = receive.load(seed, folder=root/"unforced"/key)
        if first["active_sha256"] != pin["active"]:
            raise ValueError("different receiver")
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
