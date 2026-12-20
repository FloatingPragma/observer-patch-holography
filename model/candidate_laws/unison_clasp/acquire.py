"""Complete Clasp settlements, both schedules, all twenty receivers."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import gzip
import json
import sys
import numpy as np

from ..unison_reply import packet
from ..unison_knot import runs
from ..unison_knot.circuit import returning
from . import law, setup

HERE = Path(__file__).parent
DRIVES = [(1.1, 1.0), (1.7, 1.0), (1.1, 0.0), (1.1, np.sqrt(6.04))]
ROUTES = ("short", "long")
STEPS = 18
N = 256
SEEDS = range(202612740, 202612772)


def settings(arm, probes):
    route, j, mode, k, control = arm
    if mode == "random":
        return k, dict(control=control)
    a, x = DRIVES[j]
    return setup.SEED, setup.settings(
        route,
        a,
        -x if mode == "reverse" else x,
        "cos" if mode == "reverse" else mode,
        k if probes is None else N,
        probes,
        control,
    )


def execute(job):
    folder, arm, probes = job
    key = name(arm)
    seed, args = settings(arm, probes)
    actual = law.settle(0, seed, folder, **args)
    replay = law.simulate(0, seed, late=True, **settings(arm, probes)[1])
    full = packet.full_digest(actual)
    if full != packet.full_digest(replay) or actual[0] != replay[0]:
        raise ValueError(("schedule", key))
    law.audit(*actual)
    info, tape, hand, seal = law.deliver(*actual, 0)
    if "seed" in info:
        raise ValueError("private data")
    seals = [seal]
    for site in range(1, 20):
        i, t, h, s = law.deliver(*actual, site)
        if (
            info != i
            or s["active_sha256"] != seal["active_sha256"]
            or not np.array_equal(h, hand)
            or set(t) != set(tape)
            or any(not np.array_equal(tape[c], t[c]) for c in t)
        ):
            raise ValueError(("agreement", key, site))
        seals.append(s)
    terminal = actual[2]["hand"][actual[2]["seal"] - 1, np.arange(20)]

    if arm[2] != "random" and (
        len(hand) != 2 or list(np.flatnonzero(hand[1])) != [6, 12, 13, 17]
    ):
        raise ValueError(("read location", key))
    meta = dict(
        probe=probes,
        law=actual[0]["law"],
        info=info,
        full=full,
        seals=seals,
        terminal=terminal.tolist(),
    )
    return key, meta, dict(hand=hand, **tape)


def name(arm):
    return "/".join(map(str, arm))


def pins(phase):
    return dict(
        prior=returning.pins(),
        files={
            k: packet.digest(HERE / k)
            for k in (
                "PLAN.md",
                "law.py",
                "setup.py",
                "acquire.py",
                "../unison_loom/law.py",
                "../unison_knot/circuit/returning.py",
            )
        },
        phase=phase,
        forecast=packet.digest(HERE / "forecast.json") if phase == "test" else None,
    )


def singles(phase):
    if phase == "fit":
        for control in (False, True):
            for seed in SEEDS:
                yield ("both", 0, "random", seed, control)
            for route in ROUTES:
                for j in range(len(DRIVES)):
                    yield (route, j, "reverse", N, control)
    elif phase == "test":
        for k in range(N):
            for route in ROUTES:
                yield (route, 0, "cos", k, False)
    else:
        raise ValueError("phase")


def scans(phase):
    for route in ROUTES:
        for j in range(len(DRIVES)):
            if phase == "fit":
                for control in (False, True):
                    for mode in ("cos", "sin"):
                        yield route, j, mode, control
            else:
                yield route, j, "native", False


def arms(scan):
    route, j, mode, control = scan
    for k in range(N, N + STEPS):
        yield (route, j, mode, k, control)


def scan(job):
    folder, spec = job
    bounds = np.array([[0.0, 1.0], [0.0, 1.0]])
    rows = []
    for arm in arms(spec):
        mid = bounds.mean(axis=1)
        row = execute((folder, arm, mid.tolist()))
        signs = row[2]["hand"][1, setup.SITES]
        bounds[[0, 1], (signs < 0).astype(int)] = mid
        rows.append(row)
    return rows


def batch(folder, pool, phase):
    yield from pool.map(
        execute, [(folder, a, None) for a in singles(phase)], chunksize=4
    )
    for rows in pool.map(scan, [(folder, s) for s in scans(phase)]):
        yield from rows


def paths(phase):
    return HERE / (phase + ".json.gz"), HERE / (phase + ".npz")


def generate(repo, phase):
    book, path = paths(phase)
    meta = pins(phase)
    rows = {}
    parts = {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=4) as pool:
        for key, row, tape in batch(folder, pool, phase):
            rows[key] = row
            for label, array in tape.items():
                parts.setdefault(label, []).append(array)
            if len(rows) % 256 == 0:
                print(len(rows), "settled", flush=True)
    if meta != pins(phase):
        raise ValueError("changed inputs")
    arrays = {k: np.concatenate(v, axis=0) for k, v in parts.items()}
    if path.exists() or book.exists():
        with np.load(path, allow_pickle=False) as ref:
            if set(ref.files) != set(arrays):
                raise ValueError("channels")
            for k, v in arrays.items():
                np.testing.assert_array_equal(ref[k], v, strict=True)
        if json.loads(gzip.decompress(book.read_bytes())) != dict(
            **meta, file=packet.digest(path), cases=rows
        ):
            raise ValueError("receipt")
    else:
        np.savez_compressed(path, **arrays)
        data = dict(**meta, file=packet.digest(path), cases=rows)
        book.write_bytes(
            gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0)
        )
    print(len(rows), "settled", len(arrays["hand"]), "writes")


def load(phase):
    book, path = paths(phase)
    header = json.loads(gzip.decompress(book.read_bytes()))
    rows = header.pop("cases")
    specs = list(singles(phase)) + [arm for spec in scans(phase) for arm in arms(spec)]
    if header != dict(**pins(phase), file=packet.digest(path)) or list(rows) != list(
        map(name, specs)
    ):
        raise ValueError("protocol")
    with np.load(path, allow_pickle=False) as stored:
        data = dict(stored)
    start = 0
    for arm in specs:
        row = rows[name(arm)]
        info = row["info"]
        if row["law"] != (law.CONTROL if arm[-1] else law.LAW) or info["level"] != 0:
            raise ValueError("wrong law or level")
        stop = start + info["passes"]
        tape = {k: v[start:stop] for k, v in data.items()}
        h = tape.pop("hand")
        runs.verify(row, tape, h)
        yield arm, row["probe"], (info, tape, h)
        start = stop
    if any(len(v) != start for v in data.values()):
        raise ValueError("surplus rows")


if __name__ == "__main__":
    generate(Path(sys.argv[1]), sys.argv[2])
