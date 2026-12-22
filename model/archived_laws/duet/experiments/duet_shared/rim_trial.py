"""Book a split at a selected separation and let the full law choose its end."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as duet

from . import candidate, face_trial, flight, outside


def designs():
    seed = 261220000
    for name, separation, size in (
        (duet.NAME, 2, 3072),
        (duet.NAME, 3, 1536),
        (candidate.NAME, 2, 1536),
    ):
        for k in range(size):
            yield name, face_trial.ARMS[k % 2], separation, seed
            seed += 1


def route(edge, separation, seed):
    graph = outside.contacts()
    rng = np.random.default_rng([seed, 3])
    path = list(edge)
    if rng.integers(2):
        path.reverse()
    seen = {path[0]}
    for _ in range(1, separation):
        seen.update(j for i in tuple(seen) for j in graph[i])
        choices = sorted(set(graph[path[-1]]) - seen)
        path.append(choices[rng.integers(len(choices))])
    return path


def question(law, op, rng):
    record, answers = law.compare(op, rng)
    homes = list(law.actors(op))
    assert [a["home"] for a in answers] == homes
    assert all(a["kind"] == "readiness" for a in answers)
    return [
        op.kind,
        op.index,
        op.choice,
        homes,
        [x["answer"] == "ready" for x in answers],
        [x.get("admitted") for x in answers],
        record["before"]["reserve2"],
        record["after"]["reserve2"],
        record["outcome"],
    ]


def release(task):
    folder, (name, arm, separation, seed) = task
    law, book = face_trial.prepare(name, arm, seed)
    path = route(book["edge"], separation, seed)
    rng = np.random.default_rng([seed, 4])
    booked = []
    for a, b in zip(path[1:-1], path[2:], strict=True):
        edge = sorted((a, b))
        op = duet.Opportunity(
            "reserve", law.mesh.pair.tolist().index(edge), edge.index(a)
        )
        for _ in range(128):
            row = question(law, op, rng)
            booked.append(row)
            if row[-1] == "transferred":
                break
            assert row[-1] == "waiting"
        else:
            raise RuntimeError(f"Unfinished booking at {seed}")
    assert set(np.flatnonzero(law.reserve2 == 7)) == {path[0], path[-1]}
    rng = np.random.default_rng([seed, 2])
    rows = []
    for _ in range(150000):
        row = question(law, duet.proposal(rng, law), rng)
        rows.append(row)
        if row[-1] == "transferred" and row[6] == [7, 7]:
            break
    else:
        raise RuntimeError(f"Unfinished release at {seed}")
    raw = flight.encode(rows)
    with (folder / name / f"{seed}.json.gz").open("xb") as f:
        f.write(gzip.compress(raw, compresslevel=3, mtime=0))
    return dict(
        law=name,
        arm=arm,
        separation=separation,
        seed=seed,
        preparation=book,
        booked=booked,
        contacts=len(rows),
        sha256=sha256(raw).hexdigest(),
    )


def inputs(base):
    paths = [Path(__file__), Path(face_trial.__file__), base / "PLAN.md"]
    return dict(
        numpy=np.__version__,
        sources=face_trial.pins(),
        pins={p.name: sha256(p.read_bytes()).hexdigest() for p in paths},
        caps={name: face_trial.schedule(name)[0] for name in flight.LAWS},
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    data = inputs(args.base)
    folder = args.base / "deeper"
    folder.mkdir()
    (folder / "inputs.json").write_bytes(flight.encode(data))
    for name in flight.LAWS:
        (folder / name).mkdir()
    runs = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for record in pool.map(release, ((folder, c) for c in designs()), chunksize=4):
            runs.append(record)
            if len(runs) % 256 == 0:
                print(len(runs), sum(r["contacts"] for r in runs), flush=True)
    (folder / "manifest.json").write_bytes(flight.encode(dict(**data, runs=runs)))
