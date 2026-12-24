"""Settle the three comparisons with both hands and verify the delivered records."""

import argparse
from functools import partial
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import numpy as np

from ...unison import versions
from ...unison_loom import law as loom
from .. import law, trial_booking
from ..electric_response.apparatus import Experiment
from . import work, work_packets
from .reaction import rule
from .first_use import rule as first_use
from .apparatus import Pair, Challenge

PIN = "b07fd7d1359da63afd2a4ce163e7583ede3d5e72"
SERVICE = "327868e4e75a3be802fe01c2fd727ec5ba7f703b9778c0ff8e84d52f8325c782"
HANDS = {"spindle": (law.Spindle, 638), "loom": (loom.Loom, 637)}
ARMS = ("native", "sign", "pair")
CHALLENGE = tuple((2, 241002 + 1000 * k) for k in range(12))
BOUNDARY = tuple((2, 281002 + 1000 * k) for k in range(12))
SOURCES = ("field", "meter")


def polarity(seed):
    return 1 if seed // 1000 % 2 else -1


BOOKINGS = tuple(
    (level, 231000 + 1000 * k + level) for level in (1, 2) for k in range(4)
)


def check_kernel(root):
    paths = [Path("tools/arc.mjs"), Path("tools/unison.mjs")]
    for folder in ("docs/arc/kernel", "docs/kernel"):
        paths.extend(
            p.relative_to(root) for p in (root / folder).rglob("*") if p.is_file()
        )
    listing = "".join(
        f"{sha256((root/p).read_bytes()).hexdigest()}  {p.as_posix()}\n"
        for p in sorted(paths, key=lambda p: p.as_posix())
    )
    if sha256(listing.encode()).hexdigest() != SERVICE:
        raise ValueError(f"Expected clean Collider services at {PIN}")


def settle(level, seed, hand, arm, service=None):
    exchange, stream = HANDS[hand]
    allocation = None
    reactions = None
    if arm in rule.PRICES:
        reactions = rule.Reaction(rule.PRICES[arm])
        experiment = None
    elif arm in work.PULSES:
        allocation = work.advance if service is not None else work.replay
        pulse = work.PULSES[arm]
        experiment = Experiment(False, pulse) if pulse else None
    elif arm == "pair" or arm in SOURCES:
        experiment = (
            Pair() if arm == "pair" else Challenge(arm == "field", polarity(seed))
        )
        exchange = experiment.exchange(exchange)
    elif arm == "sign":
        experiment = Experiment(True, 0)
    elif arm == "native":
        experiment = None
    elif arm == "first":
        experiment = None
        allocation = first_use.Allocate(replay=service is None)
    else:
        raise ValueError("Unknown arm")
    return loom.simulate(
        level,
        seed,
        exchange=exchange,
        hand_stream=stream,
        experiment=experiment,
        collider=service,
        allocation=allocation,
        reactions=reactions,
    )


def forward(collider, *args):
    arm = args[-1]
    command = ["node", law.HERE / "repair.mjs", collider]
    if arm in rule.PRICES:
        command = [
            "node",
            Path(__file__).parent / "reaction" / "repair.mjs",
            collider,
            str(rule.PRICES[arm]),
        ]
    with subprocess.Popen(
        command,
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        text=True,
    ) as proc:
        first = True

        def step(order, visits, loads, winner):
            nonlocal first
            request = dict(start=loads.tolist(), coins=winner.tolist())
            if first:
                request.update(order=order, visits=visits)
                first = False
            print(json.dumps(request), file=proc.stdin, flush=True)
            after, codes = json.loads(proc.stdout.readline())
            loads[:] = after
            return np.asarray(codes, dtype=np.uint8).reshape(len(loads), 3)

        try:
            result = settle(*args, service=step)
        finally:
            proc.stdin.close()
        if proc.wait():
            raise RuntimeError("Collider service failed")
        return result


def trial(root, collider, level, seed, hand, arm):
    args = level, seed, hand, arm
    log, tape, book = forward(collider, *args)
    versions.audit(log, tape, book)
    ref = settle(*args)
    if ref[0] != log:
        raise ArithmeticError("Different settlements")
    for a, b in zip((tape, book), ref[1:], strict=True):
        if a.keys() != b.keys():
            raise ArithmeticError("Different records")
        for key in a:
            np.testing.assert_array_equal(a[key], b[key], strict=True)
    name = f"L{level}-{seed}-{hand}-{arm}"
    path = root / "records" / name
    path.mkdir(parents=True, exist_ok=False)
    (path / "home.json").write_bytes(
        (json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n").encode()
    )
    np.savez_compressed(path / "pass.npz", **tape)
    np.savez_compressed(path / "versions.npz", **book)
    receive = work_packets.receive if arm in work.PULSES else loom.receive
    if arm in rule.PRICES:
        receive = partial(
            work_packets.receive, reactions=rule.Reaction(rule.PRICES[arm])
        )
    if arm == "first":
        receive = partial(work_packets.receive, contacts=first_use.verify)
    receipts = receive(path)[3]
    files = {
        p: sha256((path / p).read_bytes()).hexdigest() for p in trial_booking.FILES
    }
    print(name, log["passes"], flush=True)
    return name, dict(files=files, receipts=receipts)


def cases(scope):
    if scope == "work":
        for level, seed in work.QUIET:
            for arm in (work.PULSES if level == 2 else ("work",)):
                yield level, seed, arm
        return
    bookings, arms = {
        "first": (first_use.BOOKINGS, ("first",)),
        "forecast": (first_use.FOLLOWUP, ("first",)),
        "reaction": (rule.BOOKINGS, rule.PRICES),
        "transfer": (rule.TRANSFER, rule.PRICES),
        "challenge": (CHALLENGE, SOURCES),
        "boundary": (BOUNDARY, ARMS),
        "quiet": (BOOKINGS, ARMS),
    }[scope]
    for level, seed in bookings:
        for arm in arms:
            yield level, seed, arm


def run(root, collider, workers, scope="quiet"):
    check_kernel(collider)
    root.mkdir(parents=True, exist_ok=False)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs = [
            pool.submit(trial, root, collider, level, seed, hand, arm)
            for level, seed, arm in cases(scope)
            for hand in HANDS
        ]
        manifest = dict(job.result() for job in jobs)
    (root / "manifest.json").write_bytes(
        (json.dumps(manifest, indent=2) + "\n").encode()
    )
    audit = (
        Path(__file__).with_name("work_delivery.mjs")
        if scope in ("work", "reaction", "transfer", "first", "forecast")
        else law.HERE / "delivery.mjs"
    )
    subprocess.run(["node", audit, collider, root, scope], check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    group = parser.add_mutually_exclusive_group()
    for scope in (
        "challenge",
        "boundary",
        "work",
        "reaction",
        "transfer",
        "first",
        "forecast",
    ):
        group.add_argument(
            "--" + scope, action="store_const", const=scope, dest="scope"
        )
    args = parser.parse_args()
    run(args.root, args.collider, args.workers, args.scope or "quiet")
