"""Conditional Shuttle histories. The controller can permute only the two raw offers."""

from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

from .. import law, records
from ..run import booking, replies, versions
from . import route

HERE = Path(__file__).parent
ARMS = ("quiet", "forward", "backward", "return", "wait")
PREFIX = 36 + 192


def moves(cert, arm, step):
    if step < 36:
        return [cert["moves"][step]]
    phase = step % 2
    if arm == "forward":
        return route.rotations(cert, phase)
    if arm == "backward":
        return [(b, a) for a, b in route.rotations(cert, 1 - phase)]
    if arm == "return":
        first = route.rotations(cert, 0)
        return [(b, a) for a, b in first] if phase else first
    if arm == "wait":
        return []
    raise ValueError(arm)


def prescription(cert, arm):
    """Translate the intended matching to raw ranks before the next draw."""

    def ranks(step, order, ids, loads):
        if step >= PREFIX:
            return None
        pairs = moves(cert, arm, step)
        if len({i for pair in pairs for i in pair}) != 2 * len(pairs):
            raise ValueError("not a matching")
        if any(loads[a] == 1 or loads[b] != 1 for a, b in pairs):
            raise ValueError("wrong preparation")
        todo = {tuple(sorted(pair)) for pair in pairs}
        wanted = np.zeros(len(order), bool)
        q = loads.astype(int)
        for (a, b), index in zip(order, ids, strict=True):
            if a >= b or abs(q[a] - q[b]) > 1:
                raise ValueError("impossible hold")
            if (a, b) in todo:
                q[a], q[b] = q[b], q[a]
                todo.remove((a, b))
            # At equal loads fix a dummy sign. Every edge costs one bit.
            wanted[index] = q[a] > q[b]
        if todo:
            raise ValueError("missing contact")
        return "sign", wanted

    return ranks


def masks(seed, tape):
    """Recover the raw permutations from the archived comparisons."""
    rng = np.random.default_rng(seed)
    rng.integers(7, size=80)
    rng.permutation(80)
    swaps = []
    for t in range(PREFIX):
        a, b = rng.normal(size=(2, 120))
        swaps.append((a > b) != (tape["lo"][t] > tape["hi"][t]))
        rng.normal(size=(42, 4))
        rng.normal(size=120)
    return swaps


def execute(root, target, cert, arm):
    seed = cert["seed"]
    key = f"shuttle/L1-{seed}/{arm}"
    plan = None if arm == "quiet" else prescription(cert, arm)
    result = law.settle(1, seed, root, offer_order=plan)
    log, tape, book = result
    versions.audit(*result)
    swaps = [] if plan is None else masks(seed, tape)

    def frozen(step, *_):
        return ("swap", swaps[step]) if step < len(swaps) else None

    other = law.simulate(1, seed, 0, late=True, offer_order=frozen if swaps else None)
    if other[0] != log:
        raise ValueError("transaction or consent disagreement")
    for original, check in zip(result[1:], other[1:], strict=True):
        if original.keys() != check.keys():
            raise ValueError("column disagreement")
        for k in original:
            np.testing.assert_array_equal(original[k], check[k], strict=True)
    folder = target / key
    folder.mkdir(parents=True, exist_ok=False)
    (folder / "home.json").write_text(
        json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
    )
    np.savez_compressed(folder / "pass.npz", **tape)
    np.savez_compressed(folder / "versions.npz", **book)
    print(key, log["passes"], flush=True)
    return key, dict(
        writes=log["passes"],
        strict=log["strict_repairs"],
        raw_swaps=[np.packbits(mask).tobytes().hex() for mask in swaps],
        files={f: booking.digest(folder / f) for f in booking.FILES},
    )


def run(repo, target):
    route.check()
    cert = route.load()
    target.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        path = replies.KERNEL_FILE
        source = subprocess.check_output(
            ["git", "-C", repo, "show", booking.KERNEL + ":" + path]
        )
        if sha256(source).hexdigest() != replies.KERNEL_HASH:
            raise ValueError("wrong kernel")
        (root / path).parent.mkdir(parents=True)
        (root / path).write_bytes(source)
        (root / "package.json").write_text('{"type":"module"}')
        cases = dict(execute(root, target, cert, arm) for arm in ARMS)
    meta = dict(
        collider=booking.KERNEL,
        kernel_sha256=replies.KERNEL_HASH,
        numpy=np.__version__,
        plan=booking.digest(HERE / "PLAN.md"),
        route=booking.digest(HERE / "route.json"),
        cases=cases,
    )
    (target / "manifest.json").write_text(json.dumps(meta, indent=1) + "\n")
    receipts = {k: records.receive(target, k, pin)[-1] for k, pin in cases.items()}
    (target / "receipts.json").write_text(json.dumps(receipts, indent=1) + "\n")


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
