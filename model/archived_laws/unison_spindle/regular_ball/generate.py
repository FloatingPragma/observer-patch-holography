"""Regenerate the held-out spheres by the unmodified Spindle law."""

import argparse
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from ...unison import versions
from .. import clock_trial, law, trial_booking as booking
from ..causal_clock.replies import KERNEL_FILE, KERNEL_HASH
from ..wall_balance import arrivals, generate

HERE = Path(__file__).parent


def seeds():
    neutral = 0
    for seed in range(761093, 2**32):
        stock = np.array([0, 1, 1, 1, 1, 1, 2])[
            np.random.default_rng(seed).integers(7, size=320)
        ]
        if seed >= 761097:
            if stock.sum() != 320 or 0 not in stock:
                continue
            neutral += 1
        yield seed, stock.tolist()
        if neutral == 4:
            return


def run(repo, output):
    output.mkdir(parents=True, exist_ok=False)
    rows, seals = {}, {}
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        src = subprocess.check_output(
            ["git", "-C", repo, "show", booking.KERNEL + ":" + KERNEL_FILE]
        )
        f = root / KERNEL_FILE
        f.parent.mkdir(parents=True)
        f.write_bytes(src)
        if booking.digest(f) != KERNEL_HASH:
            raise ValueError("changed kernel")
        (root / "package.json").write_text('{"type":"module"}')
        for seed, initial in seeds():
            key = f"L2-{seed}"
            full = booking.forward(root, seed, True)
            log, tape, book = full
            if (
                initial != log["initial_loads"]
                or log["schedules_checked"] != 2
                or set(log["final_loads"]) >= {0, 2}
            ):
                raise ValueError("launch, order or stop")
            versions.audit(log, tape, book)
            ref = law.settle(2, seed)
            if log != ref[0]:
                raise ValueError("replay")
            for x, y in zip(full[1:], ref[1:], strict=True):
                if x.keys() != y.keys():
                    raise ValueError("different meters")
                for k in x:
                    np.testing.assert_array_equal(x[k], y[k], strict=True)
            row = rows[key] = generate.save(output, key, full)
            clock_trial.read(output, key, row)
            seals[key] = arrivals.all_homes(output / "records" / key, row)
            print(key, row["writes"], len(seals[key]["seals"]), flush=True)
    for name, data in [("manifest", rows), ("arrivals", seals)]:
        path = output / (name + ".json")
        path.write_text(json.dumps(data, indent=2) + "\n")
        print(name, booking.digest(path))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.repo, args.output)
