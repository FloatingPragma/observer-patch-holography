"""Check the first reunion after an unbooked strict repair with the usual instruments."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as duet

from . import flight, fork_trial, outside, rim_read


def designs():
    seed = 261270000
    for name in flight.LAWS:
        for i, j in outside.links():
            for pair in ((i, j), (j, i)):
                for _ in range(10):
                    yield name, pair, seed
                    seed += 1


def opening(cls, pair):
    loads = np.ones(20, int)
    loads[list(pair)] = [0, 2]
    law = cls(loads, *flight.layout())
    law.reserve2.fill(6)
    law.energy2 = law.total()
    law.check()
    return law


def release(folder, case):
    name, pair, seed = case
    law = opening(flight.LAWS[name], pair)
    rng = np.random.default_rng(seed)
    rows = []
    for _ in range(150000):
        op = duet.proposal(rng, law)
        rec, answers = law.compare(op, rng)
        rows.append(fork_trial.compact(op, law.actors(op), rec, answers))
        if rec["outcome"] == "transferred" and rec["before"]["reserve2"] == [7, 7]:
            break
    else:
        raise RuntimeError(f"No reunion at {seed}")
    raw = flight.encode(rows)
    with (folder / name / f"{seed}.json.gz").open("xb") as f:
        f.write(gzip.compress(raw, compresslevel=3, mtime=0))
    return dict(
        law=name,
        pair=pair,
        seed=seed,
        contacts=len(rows),
        sha256=sha256(raw).hexdigest(),
    )


def observed(rows):
    strict = [r for r in rows if r[-1] == "strict"]
    assert len(strict) == 1
    homes = strict[0][3]
    assert sorted(strict[0][4][0]) == [0, 2]
    h = rim_read.receiver((r[0], r[3], r[4][1], r[5][1]) for r in rows)
    return homes, h


def inputs(base):
    return dict(
        pins=fork_trial.pins(),
        producer=fork_trial.digest(Path(__file__)),
        plan=fork_trial.digest(base / "FREE.md"),
        numpy=np.__version__,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("--workers", type=int, default=4)
    args = p.parse_args()
    folder = args.base / "free"
    data = inputs(args.base)
    folder.mkdir()
    (folder / "inputs.json").write_bytes(flight.encode(data))
    for name in flight.LAWS:
        (folder / name).mkdir()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        runs = list(pool.map(partial(release, folder), designs(), chunksize=2))
    (folder / "manifest.json").write_bytes(flight.encode(dict(**data, runs=runs)))
    print(len(runs), "free releases", sum(r["contacts"] for r in runs), "comparisons")
