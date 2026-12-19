"""Complete settlements for neutral and unconditioned tests."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from .. import trial_booking as booking, law
from ..causal_clock.replies import KERNEL_FILE, KERNEL_HASH
from ...unison import versions

START = 721093


def openings(check=False):
    count = 0
    seed = 730093 if check else START
    while count < 8:
        stock = np.array([0, 1, 1, 1, 1, 1, 2])[
            np.random.default_rng(seed).integers(7, size=320)
        ]
        if check or (stock.sum() == 320 and 0 in stock):
            count += 1
            yield seed, stock.tolist()
        seed += 1


def generate(repo, output, check=False):
    output.mkdir(parents=True, exist_ok=False)
    manifest = {}
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        src = subprocess.check_output(
            ["git", "-C", repo, "show", booking.KERNEL + ":" + KERNEL_FILE]
        )
        if sha256(src).hexdigest() != KERNEL_HASH:
            raise ValueError("Collider kernel changed")
        (root / KERNEL_FILE).parent.mkdir(parents=True)
        (root / KERNEL_FILE).write_bytes(src)
        (root / "package.json").write_text('{"type":"module"}')
        for seed, stock in openings(check):
            key = f"L2-{seed}"
            print(key, stock.count(0), flush=True)
            log, tape, book = law.settle(2, seed, root)
            if (
                log["initial_loads"] != stock
                or log["schedules_checked"] != 2
                or set(log["final_loads"]) >= {0, 2}
                or (not check and set(log["final_loads"]) != {1})
            ):
                raise ValueError("wrong preparation or settlement")
            versions.audit(log, tape, book)
            folder = output / "records" / key
            folder.mkdir(parents=True)
            (folder / "home.json").write_text(
                json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
            )
            np.savez_compressed(folder / "pass.npz", **tape)
            np.savez_compressed(folder / "versions.npz", **book)
            receipts = booking.receive(folder)[3]
            manifest[key] = dict(
                writes=log["passes"],
                strict=log["strict_repairs"],
                receipts=receipts,
                files={f: booking.digest(folder / f) for f in booking.FILES},
            )
            print(key, log["passes"], flush=True)
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("collider", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    generate(args.collider, args.output, args.check)
