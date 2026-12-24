"""Matched L2 Spindle and Loom settlements, with two complete implementations."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from ...unison import versions
from ...unison_loom import law as loom
from .. import law, trial_booking as booking
from ..causal_clock.replies import KERNEL_FILE, KERNEL_HASH


def seeds():
    opening = 741093
    count = 0
    while count < 4:
        stock = np.array([0, 1, 1, 1, 1, 1, 2])[
            np.random.default_rng(opening).integers(7, size=320)
        ]
        if stock.sum() == 320 and 0 in stock:
            yield opening, stock.tolist()
            count += 1
        opening += 1


def save(base, key, result):
    log, tape, book = result
    path = base / "records" / key
    path.mkdir(parents=True, exist_ok=False)
    (path / "home.json").write_text(
        json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
    )
    np.savez_compressed(path / "pass.npz", **tape)
    np.savez_compressed(path / "versions.npz", **book)
    receipts = booking.receive(path)[3]
    return dict(
        writes=log["passes"],
        strict=log["strict_repairs"],
        files={f: booking.digest(path / f) for f in booking.FILES},
        receipts=receipts,
    )


def generate(repo, output):
    output.mkdir(parents=True, exist_ok=False)
    books = {"spindle": {}, "loom": {}}
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        src = subprocess.check_output(
            ["git", "-C", repo, "show", booking.KERNEL + ":" + KERNEL_FILE]
        )
        if sha256(src).hexdigest() != KERNEL_HASH:
            raise ValueError("changed Collider")
        (root / KERNEL_FILE).parent.mkdir(parents=True)
        (root / KERNEL_FILE).write_bytes(src)
        (root / "package.json").write_text('{"type":"module"}')
        for seed, stock in seeds():
            key = f"L2-{seed}"
            for name, check in [("spindle", law.settle), ("loom", loom.simulate)]:
                print(key, name, flush=True)
                result = booking.forward(root, seed, name == "spindle")
                log, tape, book = result
                if (
                    log["initial_loads"] != stock
                    or log["schedules_checked"] != 2
                    or set(log["final_loads"]) != {1}
                ):
                    raise ValueError("wrong preparation or stop")
                versions.audit(log, tape, book)
                ref = check(2, seed)
                if log != ref[0]:
                    raise ValueError("changed repair history")
                for original, replay in zip(result[1:], ref[1:], strict=True):
                    if original.keys() != replay.keys():
                        raise ValueError("replay keys")
                    for col, v in original.items():
                        np.testing.assert_array_equal(v, replay[col], strict=True)
                books[name][key] = save(output / name, key, result)
                print(key, name, log["passes"], flush=True)
            for file in ("home.json", "pass.npz"):
                if len({rows[key]["files"][file] for rows in books.values()}) != 1:
                    raise ValueError("different shared channel")
    for name, rows in books.items():
        path = output / name / "manifest.json"
        path.write_text(json.dumps(rows, indent=2) + "\n")
        print(name, booking.digest(path))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    generate(a.repo, a.output)
