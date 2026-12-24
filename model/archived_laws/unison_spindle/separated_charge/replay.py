"""Rebuild both native Level 2 panels with the pinned Collider runner."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess

from ...unison_loom import law as loom
from .. import trial_booking
from .measure import CONFIRM, HANDS, L2, canonical

REVISION = "b07fd7d1359da63afd2a4ce163e7583ede3d5e72"


def generate(root, collider, workers, *, confirmation=False):
    rev = subprocess.check_output(
        ["git", "-C", collider, "rev-parse", "HEAD"], text=True
    ).strip()
    if rev != REVISION:
        raise ValueError("Check out the pinned Large Defect Collider revision")
    subprocess.run(
        [
            "git",
            "-C",
            collider,
            "diff",
            "--exit-code",
            "HEAD",
            "--",
            "tools",
            "docs/kernel",
        ],
        check=True,
    )
    root.mkdir(exist_ok=False, parents=True)
    seeds = (
        range(22431002, 22494003, 1000)
        if confirmation
        else range(1431002, 1622003, 1000)
    )
    pins = CONFIRM if confirmation else L2
    for h in HANDS:

        def run(seed):
            key = f"L2-{seed}"
            here = root / h / "records" / key
            subprocess.run(
                [
                    "node",
                    collider / "tools/unison.mjs",
                    "run",
                    h,
                    "2",
                    str(seed),
                    "--out",
                    here,
                ],
                stdout=subprocess.DEVNULL,
                check=True,
            )
            files = {
                f: sha256((here / f).read_bytes()).hexdigest()
                for f in trial_booking.FILES
            }
            return key, dict(files=files, receipts=loom.receive(here)[3])

        with ThreadPoolExecutor(max_workers=workers) as pool:
            rows = dict(pool.map(run, seeds))
        if canonical(rows) != pins[h]:
            raise ValueError("Different deliveries")
        (root / h / "manifest.json").write_bytes(
            (json.dumps(rows, indent=2) + "\n").encode()
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("level2", type=Path)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--confirmation", action="store_true")
    args = parser.parse_args()
    generate(args.level2, args.collider, args.workers, confirmation=args.confirmation)
