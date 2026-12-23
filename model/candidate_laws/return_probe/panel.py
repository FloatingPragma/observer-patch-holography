"""Run every vote, bilateral exposure and delivery. Keep all books for rescoring."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
from pathlib import Path

from ..return_vote import law, run
from .hardware import Probe, layout
from .biased import Biased
from . import memory
from . import release

SEEDS = range(23125001, 23125513)
ARMS = ("ordinary", "turned", "straight")
NEXT = range(23126001, 23126513)
TRANSVERSE = ("ordinary", "direct", "rotated")


def settled(mesh, desk, seed, arm, *, alternative=Biased):
    if arm == "ordinary":
        sensor = None
    elif arm in release.ARMS:
        sensor = (
            release.Chamber(release.Binary(desk, seed))
            if arm == "public"
            else release.Binary(desk, seed)
        )
    elif arm in memory.FOLLOW:
        sensor = memory.Memory(desk, seed, arm)
        if arm.startswith("book"):
            sensor = release.Chamber(sensor)
    elif arm in memory.ARMS:
        sensor = memory.Memory(desk, seed, arm)
    elif arm in TRANSVERSE:
        sensor = alternative(desk, seed, rotate=arm == "direct")
    elif arm in ARMS:
        sensor = Probe(desk, seed, rotate=arm == "turned")
    else:
        raise ValueError(arm)
    result, trace = law.run(mesh, desk, seed, instrument=sensor)
    again = law.run(mesh, desk, seed, reverse=True, instrument=sensor)
    if (result, trace) != again:
        raise ValueError("order changed the votes or records")
    inputs, history = result
    common = law.read(history[0])
    if set(history) != set(mesh[1]) or set(common) != set(desk):
        raise ValueError("missing delivery")
    if any(law.read(page) != common for page in history.values()):
        raise ValueError("books disagree")
    for address, (authors, words) in inputs.items():
        aligned = tuple(
            law.rechart(w, mesh[2][h, address[0]], law.ports)
            for h, w in zip(authors, words, strict=True)
        )
        if (
            aligned != common[address]
            or aligned[0] != aligned[1]
            or aligned[0] == law.blank
        ):
            raise ValueError("authors disagree")
    return result


def pack(job):
    root, seed, arms = job
    mesh, desk = law.issue(next(run.screens()))
    plans = layout(desk)
    assert len(plans) == 12 and plans[6][0] == 3
    panel = {}
    for arm in arms:
        result = settled(mesh, desk, seed, arm)
        raw = (
            json.dumps(run.archive(result), sort_keys=True, separators=(",", ":"))
            + "\n"
        ).encode()
        with (root / arm / f"{seed}.json.gz").open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
        panel[arm] = sha256(raw).hexdigest()
    return seed, panel


def settle(
    root, workers=4, biased=False, *, sequential=False, public=False, follow=False
):
    arms, seeds = (TRANSVERSE, NEXT) if biased else (ARMS, SEEDS)
    if sequential:
        arms, seeds = memory.ARMS, memory.SEEDS
    if public:
        arms, seeds = release.ARMS, release.SEEDS
    if follow:
        arms, seeds = memory.FOLLOW, memory.FRESH
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement")
    for arm in arms:
        (root / arm).mkdir(parents=True, exist_ok=False)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        panel = dict(pool.map(pack, [(root, seed, arms) for seed in seeds]))
    (root / "manifest.json").write_text(
        json.dumps(panel, sort_keys=True, indent=2) + "\n",
        encoding="utf-8",
        newline="\n",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("--workers", type=int, default=4)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--biased", action="store_true")
    mode.add_argument("--memory", action="store_true")
    mode.add_argument("--public", action="store_true")
    mode.add_argument("--follow", action="store_true")
    args = cli.parse_args()
    settle(
        args.root,
        args.workers,
        args.biased,
        sequential=args.memory,
        public=args.public,
        follow=args.follow,
    )
