"""Free Level 0 releases for Duet and the shared comparison."""

import argparse
import gzip
import json
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as duet

from . import candidate

STEPS = 12
PANEL = {"ordinary": 192, "raised": 192, "neighbour": 96}
LAWS = {duet.NAME: duet.ExponentialRepair, candidate.NAME: candidate.SharedRepair}


def designs(repeat=False):
    seed = 260131000 if repeat else 260121000
    panel = {"ordinary": 384, "raised": 384} if repeat else PANEL
    for name in ([candidate.NAME] if repeat else LAWS):
        for profile, repeats in panel.items():
            for sign in (-1, 1):
                for hand in ("upper", "mixed"):
                    for i in range(repeats):
                        yield name, profile, sign, hand, seed
                        seed += 1


@lru_cache(maxsize=1)
def layout():
    return duet.graph()


def prepare(name, profile, sign, hand):
    loads = np.ones(20, dtype=int)
    loads[0] += sign
    law = LAWS[name](loads, *layout())
    law.reserve2.fill(38 if profile == "raised" else 18)
    if profile == "neighbour":
        law.reserve2[6] = 38
    law.hands[1:] = np.eye(5)[4]
    if hand == "upper":
        law.hands[0] = np.eye(5)[4]
    law.energy2 = law.total()
    law.check()
    return law


def encode(value):
    return json.dumps(
        value, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode()


def release(setting):
    directory, options = setting
    name, profile, sign, hand, seed = options
    rng = np.random.default_rng(seed)
    law = prepare(name, profile, sign, hand)
    records = []
    holder = 0
    ticks = 0
    seen = False
    for _ in range(5000):
        op = duet.proposal(rng, law)
        packet, readings = law.compare(op, rng)
        homes = list(law.actors(op))
        bits = [x["answer"] == "ready" for x in readings[: len(homes)]]
        masks = [x.get("admitted") for x in readings[: len(homes)]]
        tags = [[x["home"], x["kind"], x["answer"]] for x in readings[len(homes) :]]
        records.append([homes, packet, bits, masks, tags])
        if holder in homes:
            j = homes.index(holder)
            ticks += bits[j]
            holder = homes[packet["after"]["load"].index(1 + sign)]
        seen |= 13 in homes
        if ticks >= STEPS and seen:
            break
    else:
        raise RuntimeError(f"Unfinished release {seed}")
    raw = encode(records)
    with (directory / name / f"{seed}.json.gz").open("xb") as f:
        f.write(gzip.compress(raw, compresslevel=3, mtime=0))
    return dict(
        law=name,
        profile=profile,
        sign=sign,
        hand=hand,
        seed=seed,
        contacts=len(records),
        sha256=sha256(raw).hexdigest(),
    )


def run(directory, workers, repeat):
    directory.mkdir()
    choices = list(designs(repeat))
    for name in {row[0] for row in choices}:
        (directory / name).mkdir()
    pins = {
        f.parent.name + "/" + f.name: sha256(f.read_bytes()).hexdigest()
        for f in (Path(duet.__file__), Path(candidate.__file__), Path(__file__))
    }
    runs = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for r in pool.map(release, ((directory, s) for s in choices), chunksize=4):
            runs.append(r)
            if len(runs) % 192 == 0:
                print(len(runs), sum(t["contacts"] for t in runs), flush=True)
    data = dict(numpy=np.__version__, pins=pins, repeat=repeat, runs=runs)
    (directory / "manifest.json").write_bytes(encode(data))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--repeat", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable the repair checks")
    run(args.directory, args.workers, args.repeat)
