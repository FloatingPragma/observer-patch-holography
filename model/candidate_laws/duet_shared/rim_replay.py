"""Check all proposals and all delivered launch and receiver addresses."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from hashlib import sha256
import json
from math import exp, sqrt
from pathlib import Path

import numpy as np

from . import candidate, echo, face_replay, face_trial, rim_field, rim_read, rim_trial


def paid_route(record, caps):
    """Check the drawn route by all-pairs distances and the booked holds separately."""
    name = record["law"]
    shared = name == candidate.NAME
    live = face_replay.launch(record, caps[name])
    dirs = np.random.default_rng([record["seed"], 3])
    start = sorted(live)[dirs.integers(2)]
    mover = next(h for h in live if h != start)
    rng = np.random.default_rng([record["seed"], 4])
    graph = rim_field.distances()
    edges = face_replay.addresses()[0]
    p = exp((sqrt(5) - 3) / 32)
    z = exp(-1 / 32)
    k = 0
    for d in range(2, record["separation"] + 1):
        possible = np.flatnonzero((graph[mover] == 1) & (graph[start] == d))
        target = int(dirs.choice(possible))
        homes = sorted([mover, target])
        idx = edges.index(homes)
        for _ in range(128):
            admitted = rng.random() if shared else None
            mask = []
            ready = []
            for h in homes:
                gate = z if h == mover else 1.0
                flag = bool(admitted < gate) if shared else None
                mask.append(flag)
                ready.append(
                    bool(
                        rng.random() < p * (1 if shared else gate) and flag is not False
                    )
                )
            before = [6 + int(h == mover) for h in homes]
            moved = all(ready)
            row = [
                "reserve",
                idx,
                homes.index(mover),
                homes,
                ready,
                mask,
                before,
                before[::-1] if moved else before,
                "transferred" if moved else "waiting",
            ]
            assert row == record["booked"][k]
            k += 1
            if moved:
                mover = target
                break
        else:
            raise ValueError("Too many preparation attempts")
    assert k == len(record["booked"])
    return sorted([start, mover])


def check(folder, caps, task):
    record, report = task
    start = paid_route(record, caps)
    rows = echo.packet(folder, record)
    target = face_replay.check_free(record, start, rows)
    clocks = [
        sum(r[0] == kind and r[4][r[2]] and r[6][r[2]] == 7 for r in rows)
        for kind in ("load", "face")
    ]
    assert report == [record["law"], start, target, clocks]
    return len(record["preparation"]["attempts"]) + len(record["booked"]), len(rows)


def audit(base, workers):
    folder = base / "deeper"
    data = json.loads((folder / "inputs.json").read_bytes())
    expected = rim_trial.inputs(base)
    assert data["pins"] == expected["pins"] and data["sources"] == expected["sources"]
    assert data["numpy"] == expected["numpy"]
    for name, p in data["caps"].items():
        assert abs(face_trial.schedule(name)[0] - p) < 1e-12
    page = json.loads((base / "deeper.json").read_bytes())["deeper"]
    assert (
        page["manifest"] == sha256((folder / "manifest.json").read_bytes()).hexdigest()
    )
    jobs = zip(rim_read.cases(folder), page["records"], strict=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        counts = list(pool.map(partial(check, folder, data["caps"]), jobs, chunksize=8))
    print(
        len(counts),
        "releases,",
        sum(k for k, _ in counts),
        "booked and",
        sum(n for _, n in counts),
        "free comparisons",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("--workers", type=int, default=4)
    args = p.parse_args()
    audit(args.base, args.workers)
