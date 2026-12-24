"""Run matched complete Spindle and Loom histories on the pinned Collider."""

import argparse
import json
from pathlib import Path
import subprocess

from ..paired_signals import standalone
from ..regular_ball import prospective
from ..wall_clock import replication
from .. import trial_booking

KEYS = tuple(f"L2-{k}093" for k in range(821, 829))
ARMS = ("spindle", "loom")
HERE = Path(__file__).parent


def generate(ldc, base):
    for arm in ARMS:
        target = base / arm
        standalone.run(target, ldc, KEYS, arm=arm)
        book = {}
        for key in KEYS:
            folder = target / "records" / key
            subprocess.run(
                ["node", ldc / "tools/unison.mjs", "verify", folder, "--law", arm],
                check=True,
            )
            log = json.loads((folder / "home.json").read_bytes())
            if key != f"L2-{log['seed']}" or log["level"] != 2:
                raise ValueError("different booking")
            book[key] = replication.read(target, key)[0]
        path = target / "manifest.json"
        prospective.write(path, book)
        print(arm, trial_booking.digest(path), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ldc", type=Path)
    parser.add_argument("base", type=Path)
    args = parser.parse_args()
    generate(args.ldc, args.base)
