"""One transferable half. Native runs stop on the 48th receipt, never on a clock fit."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as duet

from . import candidate, flight


def designs():
    seed = 261001000
    for name in flight.LAWS:
        for arm, number in (("train", 32), ("test", 64), ("empty", 4)):
            for i in range(number):
                yield name, arm, (0, 13)[i % 2], seed
                seed += 1


def prepare(name, origin, empty):
    law = flight.LAWS[name](np.ones(20, int), *flight.layout())
    law.reserve2.fill(6)
    if not empty:
        law.reserve2[origin] += 1
    law.energy2 = law.total()
    law.hands[:] = np.eye(5)[4]
    law.check()
    return law


def release(task):
    directory, setting = task
    name, arm, origin, seed = setting
    law = prepare(name, origin, arm == "empty")
    rng = np.random.default_rng(seed)
    rows = []
    paid = 0
    for _ in range(2048 if arm == "empty" else 60000):
        op = duet.proposal(rng, law)
        row, answers = law.compare(op, rng)
        homes = list(law.actors(op))
        bits = [x["answer"] == "ready" for x in answers]
        admitted = [x.get("admitted") for x in answers]
        assert len(answers) == len(homes) and all(
            x["kind"] == "readiness" for x in answers
        )
        rows.append(
            [
                op.kind,
                op.index,
                op.choice,
                homes,
                bits,
                admitted,
                row["before"]["reserve2"],
                row["after"]["reserve2"],
                row["outcome"],
            ]
        )
        paid += row["outcome"] == "transferred"
        if paid == 48:
            break
    if paid != (0 if arm == "empty" else 48):
        raise RuntimeError(f"Unfinished release {seed}")
    raw = flight.encode(rows)
    with (directory / name / f"{seed}.json.gz").open("xb") as f:
        f.write(gzip.compress(raw, compresslevel=3, mtime=0))
    return dict(
        law=name,
        arm=arm,
        origin=origin,
        seed=seed,
        contacts=len(rows),
        sha256=sha256(raw).hexdigest(),
    )


def manifest(directory):
    data = json.loads((directory / "manifest.json").read_bytes())
    assert [(r["law"], r["arm"], r["origin"], r["seed"]) for r in data["runs"]] == list(
        designs()
    )
    return data["runs"]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the repair checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    args.directory.mkdir()
    for name in flight.LAWS:
        (args.directory / name).mkdir()
    pins = {
        p.parent.name + "/" + p.name: sha256(p.read_bytes()).hexdigest()
        for p in map(
            Path, (duet.__file__, candidate.__file__, flight.__file__, __file__)
        )
    }
    runs = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for run in pool.map(release, ((args.directory, x) for x in designs())):
            runs.append(run)
            if len(runs) % 8 == 0:
                print(len(runs), sum(r["contacts"] for r in runs), flush=True)
    (args.directory / "manifest.json").write_bytes(
        flight.encode(dict(pins=pins, runs=runs, numpy=np.__version__))
    )
