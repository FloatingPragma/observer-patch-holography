"""Shoot either sign into a repaired junction. Keep every comparison."""

import argparse
from collections import deque
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as duet

from . import candidate, flight

ROUTES = (
    (10, 14, 13),
    (11, 12, 13),
    (6, 15, 10),
    (6, 16, 11),
    (15, 6, 16),
    (16, 6, 15),
    (6, 15, 5),
    (6, 16, 7),
)
CODES = tuple("ABCDEFGH")
SAMPLES = {"calibration": (261130000, 192, 1), "held": (261140000, 384, -1)}


def designs(stage):
    index, n, tau = SAMPLES[stage]
    for name in flight.LAWS:
        for code in CODES:
            for sigma in (-1, 1):
                for _ in range(n):
                    yield name, code, sigma, tau, index
                    index += 1


@lru_cache(maxsize=1)
def routes():
    ids = np.random.default_rng(261129901).permutation(len(ROUTES))
    return {c: ROUTES[i] for c, i in zip(CODES, ids, strict=True)}


def pay_path(start, end):
    q = deque([(start,)])
    visited = {start}
    while q:
        path = q.popleft()
        if path[-1] == end:
            return path
        for edge in flight.layout()[0].pair.tolist():
            if path[-1] in edge:
                other = edge[1 - edge.index(path[-1])]
                if other not in visited:
                    visited.add(other)
                    q.append((*path, other))
    raise ValueError("No funding route")


def booking(route, sigma, tau):
    def op(kind, a, b, bit):
        i = flight.layout()[0].pair.tolist().index(sorted((a, b)))
        return duet.Opportunity(kind, i, int(bit))

    def move(a, b, s):
        return op("load", a, b, (b < a) == (s > 0))

    a, b, c = route
    yield move(a, b, tau)
    yield op("load", b, c, 0)
    for donor, target in ((b, 6), (c, 0)):
        path = pay_path(donor, target)
        for h, k in zip(path, path[1:]):
            yield op("reserve", h, k, h > k)
    yield move(0, 6, sigma)


def opening(name, route, sigma, tau):
    a, b, c = route
    loads = np.ones(20, int)
    loads[[0, a, c]] = [1 + sigma, 1 + tau, 1 - tau]
    law = flight.LAWS[name](loads, *flight.layout())
    law.reserve2.fill(6)
    law.reserve2[[a, b]] = 7
    law.hands[:] = np.eye(5)[4]
    law.energy2 = law.total()
    law.check()
    return law


def compact(event, homes, record, answers):
    def view(when):
        a = record[when]
        return [a[key] for key in ("load", "reserve2", "electric")]

    return [
        event.kind,
        event.index,
        event.choice,
        list(homes),
        view("before"),
        view("after"),
        [[r["kind"], r["home"], r["answer"], r.get("admitted")] for r in answers],
        record["outcome"],
    ]


def release(task):
    directory, (name, code, sigma, tau, seed) = task
    route = routes()[code]
    law = opening(name, route, sigma, tau)
    rows = []
    rng = np.random.default_rng([seed, 0])
    apparatus = {i: np.eye(5) for i in range(20)}
    for event in booking(route, sigma, tau):
        for _ in range(128):
            record, answers = law.compare(event, rng, analyser_override=apparatus)
            rows.append(compact(event, law.actors(event), record, answers))
            if record["outcome"] != "waiting":
                assert record["outcome"] in ("odd", "strict", "transferred")
                break
        else:
            raise RuntimeError(f"Unfinished booking {seed}")
    assert np.all(law.reserve2 == 6) and law.load[6] == 1 + sigma and law.load[0] == 1
    assert (law.load != 1).sum() == 1 and int(law.electric @ law.electric) == 3
    split = len(rows)
    rng = np.random.default_rng([seed, 1])
    for _ in range(8192):
        event = duet.proposal(rng, law)
        record, answers = law.compare(event, rng)
        rows.append(compact(event, law.actors(event), record, answers))
        if (
            record["outcome"] == "released"
            or record["before"]["load"] != record["after"]["load"]
        ):
            break
    else:
        raise RuntimeError(f"Unfinished trial {seed}")
    raw = flight.encode(rows)
    if directory is not None:
        with (directory / name / f"{seed}.json.gz").open("xb") as f:
            f.write(gzip.compress(raw, compresslevel=3, mtime=0))
    info = dict(
        law=name,
        code=code,
        sign=sigma,
        source=tau,
        route=route,
        seed=seed,
        booked=split,
        free=len(rows) - split,
        sha256=sha256(raw).hexdigest(),
    )
    return (info, rows) if directory is None else info


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def pins():
    paths = map(Path, (duet.__file__, candidate.__file__, flight.__file__, __file__))
    return {p.parent.name + "/" + p.name: digest(p) for p in paths}


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("stage", choices=tuple(SAMPLES))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    base, stage = args.directory, args.stage
    settings = dict(pins=pins(), plan=digest(base / "PLAN.md"), numpy=np.__version__)
    if stage == "held":
        settings["forecast"] = digest(base / "forecast.json")
    folder = base / stage
    folder.mkdir()
    (folder / "inputs.json").write_bytes(flight.encode(settings))
    for name in flight.LAWS:
        (folder / name).mkdir()
    runs = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for r in pool.map(release, ((folder, c) for c in designs(stage)), chunksize=12):
            runs.append(r)
            if len(runs) % 512 == 0:
                print(len(runs), sum(t["free"] for t in runs), flush=True)
    (folder / "manifest.json").write_bytes(flight.encode(dict(**settings, runs=runs)))


if __name__ == "__main__":
    main()
