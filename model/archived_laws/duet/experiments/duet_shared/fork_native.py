"""Transfer the junction experiment to the law's default hands and analysers."""

from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as duet

from . import flight, fork_trial as trial


def designs():
    seed = 261160000
    for law in flight.LAWS:
        for code in trial.CODES:
            for sign in (-1, 1):
                for _ in range(320):
                    yield law, code, sign, -1, seed
                    seed += 1


def opening(name, route, sign, tau):
    a, b, c = route
    loads = np.ones(20, int)
    loads[[0, a, c]] = [1 + sign, 1 + tau, 1 - tau]
    model = flight.LAWS[name](loads, *flight.layout())
    model.reserve2.fill(6)
    model.reserve2[[a, b]] = 7
    model.energy2 = model.total()
    model.check()
    return model


def release(task):
    directory, (name, code, sign, tau, seed) = task
    route = trial.routes()[code]
    model = opening(name, route, sign, tau)
    rows = []

    def record(event):
        row, bits = model.compare(event, rng)
        rows.append(trial.compact(event, model.actors(event), row, bits))
        return row

    rng = np.random.default_rng([seed, 0])
    for op in trial.booking(route, sign, tau):
        for _ in range(128):
            if record(op)["outcome"] != "waiting":
                break
        else:
            raise RuntimeError(f"Unfinished booking {seed}")
    assert np.all(model.reserve2 == 6) and model.load[6] == 1 + sign
    assert (model.load != 1).sum() == 1 and int(model.electric @ model.electric) == 3
    split = len(rows)
    rng = np.random.default_rng([seed, 1])
    for _ in range(8192):
        row = record(duet.proposal(rng, model))
        if (
            row["outcome"] == "released"
            or row["before"]["load"] != row["after"]["load"]
        ):
            break
    else:
        raise RuntimeError(f"Unfinished release {seed}")
    raw = flight.encode(rows)
    info = dict(
        law=name,
        code=code,
        sign=sign,
        source=tau,
        route=route,
        seed=seed,
        booked=split,
        free=len(rows) - split,
        sha256=sha256(raw).hexdigest(),
    )
    if directory is None:
        return info, rows
    with (directory / name / f"{seed}.json.gz").open("xb") as f:
        f.write(gzip.compress(raw, compresslevel=3, mtime=0))
    return info


def inputs(root):
    return dict(
        pins=trial.pins(),
        native=trial.digest(Path(__file__)),
        reader=trial.digest(Path(__file__).with_name("fork_bounds.py")),
        plan=trial.digest(root / "NATIVE.md"),
        forecast=trial.digest(root / "forecast.json"),
        numpy=np.__version__,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    base = Path(sys.argv[1])
    folder = base / "native"
    settings = inputs(base)
    folder.mkdir()
    (folder / "inputs.json").write_bytes(flight.encode(settings))
    for name in flight.LAWS:
        (folder / name).mkdir()
    with ProcessPoolExecutor(max_workers=4) as pool:
        runs = list(pool.map(release, ((folder, c) for c in designs()), chunksize=12))
    (folder / "manifest.json").write_bytes(flight.encode(dict(**settings, runs=runs)))
    print(
        len(runs),
        "releases,",
        sum(r["free"] for r in runs),
        "free,",
        sum(r["booked"] for r in runs),
        "booked",
    )
