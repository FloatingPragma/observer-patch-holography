"""Complete settlements, independent legal replay and verified local copies."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from ..unison_spindle import trial_booking as booking
from ..unison_spindle.causal_clock.replies import KERNEL_FILE, KERNEL_HASH
from . import law

HERE = Path(__file__).parent
ROOT = HERE / "sample"
STARTS = [(level, 1480000 + level * 1000 + j) for level in (1, 2) for j in range(1, 5)]


PREFIX = [(2, s) for s in range(1492001, 1492005)]


def panel(root):
    if root.name == "confirm":
        return [(3, 1513001)], "CONFIRM_PLAN.md"
    if root.name == "phase":
        return [(3, 1503001)], "PHASE_PLAN.md"
    if root.name == "prefix":
        return PREFIX, "PREFIX_PLAN.md"
    if root.name == "sample":
        return STARTS, "PLAN.md"
    raise ValueError("expected a panel named sample, prefix, phase or confirm")


def check_copies(log, tape, book):
    law.audit(log, tape, book)
    first = law.deliver(log, tape, book, 0)
    last = law.deliver(log, tape, book, len(log["faces"]) - 1)
    info, meters, signs, receipt = first
    if (
        "seed" in info
        or info != last[0]
        or receipt["active_sha256"] != last[3]["active_sha256"]
        or info["passes"] != log["passes"]
    ):
        raise ValueError("different histories")
    for name in meters:
        np.testing.assert_array_equal(meters[name], last[1][name], strict=True)
    np.testing.assert_array_equal(signs, last[2], strict=True)
    return [receipt, last[3]]


def one(args):
    kernel, root, level, seed = args
    key = f"L{level}-{seed}"
    log, tape, book = law.settle(level, seed, kernel)
    again = law.simulate(level, seed, late=True)
    if log != again[0]:
        raise ValueError("different comparison histories")
    for original, late in zip((tape, book), again[1:], strict=True):
        if original.keys() != late.keys():
            raise ValueError("replay columns")
        for name in original:
            np.testing.assert_array_equal(original[name], late[name], strict=True)
    seals = check_copies(log, tape, book)
    dest = root / key
    dest.mkdir()
    (dest / "home.json").write_text(
        json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
    )
    np.savez_compressed(dest / "pass.npz", **tape)
    np.savez_compressed(dest / "versions.npz", **book)
    print(key, log["passes"], log["strict_repairs"], flush=True)
    return key, dict(
        writes=log["passes"],
        strict=log["strict_repairs"],
        seals=seals,
        files={f: booking.digest(dest / f) for f in booking.FILES},
    )


def generate(repo, target):
    starts, plan = panel(target)
    code = subprocess.check_output(
        ["git", "-C", repo, "show", booking.KERNEL + ":" + KERNEL_FILE]
    )
    if sha256(code).hexdigest() != KERNEL_HASH:
        raise ValueError("wrong Collider kernel")
    target.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory() as name:
        base = Path(name)
        (base / KERNEL_FILE).parent.mkdir(parents=True)
        (base / KERNEL_FILE).write_bytes(code)
        (base / "package.json").write_text('{"type":"module"}')
        with ProcessPoolExecutor(max_workers=4) as pool:
            cases = dict(pool.map(one, [(base, target, *s) for s in starts]))
    meta = dict(
        collider=booking.KERNEL,
        kernel_sha256=KERNEL_HASH,
        numpy=np.__version__,
        plan=booking.digest(HERE / plan),
        cases=cases,
    )
    (target / "manifest.json").write_text(json.dumps(meta, indent=1) + "\n")


def manifest(root=ROOT):
    starts, plan = panel(root)
    data = json.loads((root / "manifest.json").read_bytes())
    if (
        data["collider"] != booking.KERNEL
        or data["kernel_sha256"] != KERNEL_HASH
        or data["plan"] != booking.digest(HERE / plan)
        or list(data["cases"]) != [f"L{level}-{s}" for level, s in starts]
    ):
        raise ValueError("archive panel changed")
    return data["cases"]


def receive(key, receiver=0, root=ROOT):
    row = manifest(root)[key]
    dest = root / key
    if row["files"] != {f: booking.digest(dest / f) for f in booking.FILES}:
        raise ValueError("archive files changed")
    log = json.loads((dest / "home.json").read_bytes())
    with np.load(dest / "pass.npz") as inputs, np.load(dest / "versions.npz") as saved:
        tape, book = dict(inputs), dict(saved)
    if (
        key != f"L{log['level']}-{log['seed']}"
        or row["writes"] != log["passes"]
        or row["strict"] != log["strict_repairs"]
    ):
        raise ValueError("wrong preparation")
    law.audit(log, tape, book)
    info, meters, hands, seal = law.deliver(log, tape, book, receiver)
    if "seed" in info or seal["receiver"] != receiver or seal not in row["seals"]:
        raise ValueError("unverified delivery")
    return info, meters, hands, row["seals"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("target", type=Path)
    args = parser.parse_args()
    generate(args.collider, args.target)
