"""Two strictly repaired preparations with the same one-home clock means."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as duet

from . import candidate, flight, outside

FRONT = outside.FACE
BACK = frozenset(range(5))
RING = frozenset(range(20)) - FRONT - BACK
SIZES = {"ring": 512, "face": 1024}
BASE = {"ring": 261030000, "face": 261040000}
ARMS = ("belts", "spokes")


def group(edge):
    if RING.issuperset(edge):
        return "ring"
    if RING.isdisjoint(edge):
        return "caps"
    return "spokes"


@lru_cache(maxsize=2)
def schedule(name):
    """Match the two caps' total occupation, before any experimental samples."""
    edges = outside.links()
    graph = outside.contacts()
    for cap in (FRONT, BACK):
        assert all(
            len(set(graph[h]) & cap) == 2 and len(set(graph[h]) & RING) == 1
            for h in cap
        )
    classes = {
        g: tuple(e for e in edges if group(e) == g) for g in ("caps", "spokes", "ring")
    }
    assert all(len(l) == 10 for l in classes.values())
    visits = outside.forward(name == candidate.NAME)
    incidence = np.array([[int(h in p) for h in range(20)] for p in outside.PAIRS])
    summary = {
        g: visits[[edges.index(e) for e in subset]].mean(axis=0)
        for g, subset in classes.items()
    }
    at_cap = {g: float((v @ incidence)[list(FRONT)].sum()) for g, v in summary.items()}
    prob = (at_cap["spokes"] - at_cap["ring"]) / (at_cap["caps"] - at_cap["ring"])
    assert 0 < prob < 1
    contrast = prob * summary["caps"] + (1 - prob) * summary["ring"] - summary["spokes"]
    assert np.max(np.abs(contrast @ incidence)) < 1e-12
    return prob, classes


def designs(stage):
    index = BASE[stage]
    for name in flight.LAWS:
        for arm in ARMS:
            for _ in range(SIZES[stage]):
                yield name, arm, index
                index += 1


def opening(name, arm, seed):
    prob, classes = schedule(name)
    draw = np.random.default_rng([seed, 0])
    kind = ("caps" if draw.random() < prob else "ring") if arm == "belts" else "spokes"
    return classes[kind][draw.integers(10)], int(draw.integers(2))


def prepare(name, arm, seed):
    """Book a single load question until the pair settles. Keep every failure."""
    edge, flip = opening(name, arm, seed)
    mesh = flight.layout()[0]
    op = duet.Opportunity("load", mesh.pair.tolist().index(list(edge)), 0)
    loads = np.ones(20, int)
    loads[list(edge)] = [2, 0] if flip else [0, 2]
    law = flight.LAWS[name](loads, *flight.layout())
    law.reserve2.fill(6)
    law.energy2 = law.total()
    law.hands[:] = np.eye(5)[4]
    law.check()
    rng = np.random.default_rng([seed, 1])
    book = {h: np.eye(5) for h in edge}
    attempts = []
    for _ in range(128):
        record, answers = law.compare(op, rng, analyser_override=book)
        attempts.append([record["outcome"], [r["answer"] for r in answers]])
        if record["outcome"] == "strict":
            assert record["after"]["reserve2"] == [7, 7] and np.all(law.load == 1)
            assert all(x["answer"] in (3, 4) for x in answers if x["kind"] == "phase")
            return law, dict(edge=edge, flip=flip, attempts=attempts)
        assert record["outcome"] == "waiting"
    raise RuntimeError(f"No strict preparation at {seed}")


def release(task):
    folder, (name, arm, seed) = task
    law, book = prepare(name, arm, seed)
    rng = np.random.default_rng([seed, 2])
    rows = []
    for _ in range(150000):
        op = duet.proposal(rng, law)
        record, answers = law.compare(op, rng)
        homes = list(law.actors(op))
        assert [x["home"] for x in answers] == homes
        assert all(x["kind"] == "readiness" for x in answers)
        before = record["before"]["reserve2"]
        after = record["after"]["reserve2"]
        rows.append(
            [
                op.kind,
                op.index,
                op.choice,
                homes,
                [x["answer"] == "ready" for x in answers],
                [x.get("admitted") for x in answers],
                before,
                after,
                record["outcome"],
            ]
        )
        if record["outcome"] == "transferred" and before == [7, 7]:
            break
    else:
        raise RuntimeError(f"Unfinished release {seed}")
    raw = flight.encode(rows)
    with (folder / name / f"{seed}.json.gz").open("xb") as f:
        f.write(gzip.compress(raw, compresslevel=3, mtime=0))
    return dict(
        law=name,
        arm=arm,
        seed=seed,
        preparation=book,
        contacts=len(rows),
        sha256=sha256(raw).hexdigest(),
    )


def pins():
    return {
        p.parent.name + "/" + p.name: sha256(p.read_bytes()).hexdigest()
        for p in map(
            Path,
            (
                duet.__file__,
                candidate.__file__,
                flight.__file__,
                outside.__file__,
                __file__,
            ),
        )
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("stage", choices=tuple(SIZES))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    base, stage = args.directory, args.stage
    folder = base / stage
    data = dict(
        numpy=np.__version__,
        pins=pins(),
        caps={name: schedule(name)[0] for name in flight.LAWS},
    )
    if stage == "face":
        data["forecast"] = sha256((base / "forecast.json").read_bytes()).hexdigest()
    folder.mkdir(parents=True)
    (folder / "inputs.json").write_bytes(flight.encode(data))
    for name in flight.LAWS:
        (folder / name).mkdir()
    runs = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for r in pool.map(release, ((folder, c) for c in designs(stage)), chunksize=2):
            runs.append(r)
            if len(runs) % 128 == 0:
                print(len(runs), sum(t["contacts"] for t in runs), flush=True)
    (folder / "manifest.json").write_bytes(flight.encode(dict(**data, runs=runs)))
