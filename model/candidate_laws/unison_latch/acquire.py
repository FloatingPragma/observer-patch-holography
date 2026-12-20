"""Complete Latch settlements, both schedules, all twenty receivers."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import gzip
import json
import sys
import numpy as np

from ..unison_reply import packet
from ..unison_knot import runs
from ..unison_knot.circuit import returning
from . import law
from functools import lru_cache

HERE = Path(__file__).parent
SEED = 202612740
N = 512
STEPS = 16
SEEDS = range(SEED, SEED + 32)


@lru_cache(maxsize=1)
def banks():
    with np.load(HERE / "rays.npz", allow_pickle=False) as data:
        return data["rays"]


def choices(k):
    return tuple(
        int(np.random.default_rng([202612772, k, a]).integers(2)) for a in (3, 4)
    )


class Draws:
    def __init__(self, k, probes):
        self.rng = np.random.default_rng([202612773, k])
        self.probes = probes

    def random(self, n):
        u = self.rng.random(n)
        if self.probes is not None:
            if n != 3:
                raise ValueError("unexpected active signs")
            u[1:] = self.probes
            self.probes = None
        return u


def settings(arm, probes):
    mode, i, j, k, control = arm
    if mode == "random":
        return k, dict(control=control)

    def source(seed):
        if seed == [SEED, 638]:
            return Draws(k if mode == "fresh" else N, probes)
        if seed != SEED:
            raise ValueError("seed")
        return np.random.default_rng(seed)

    def instrument(write, site):
        if write == 1 and site in (3, 4):
            return banks()[site - 3, i if site == 3 else j]

    return SEED, dict(source=source, instrument=instrument, control=control)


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

    if arm[0] != "random" and (
        len(hand) != 1 or list(np.flatnonzero(hand[0])) != [0, 3, 4]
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
    names = [
        "law.py",
        "acquire.py",
        "PLAN.md",
        "../unison_clasp/law.py",
        "../unison_loom/law.py",
    ]
    if phase == "test":
        names += [
            "forecast.json",
            "rays.npz",
            "forecast.py",
            "fit.json.gz",
            "../unison_loom/reader.py",
        ]
    return dict(
        phase=phase,
        prior=returning.pins(),
        files={k: packet.digest(HERE / k) for k in names},
    )


def singles(phase):
    if phase == "fit":
        for control in law.TAGS:
            for seed in SEEDS:
                yield ("random", 0, 0, seed, control)
    elif phase == "test":
        for k in range(N):
            yield ("fresh", *choices(k), k, None)
    else:
        raise ValueError("phase")


def scans(phase):
    if phase == "test":
        for control in law.TAGS:
            for i in range(2):
                for j in range(2):
                    for mode in ("left", "plus", "minus"):
                        yield mode, i, j, control


def arms(spec):
    mode, i, j, ctrl = spec
    for k in range(STEPS):
        yield mode, i, j, k, ctrl


def thresholds(mode, mid):
    if mode == "left":
        return [mid, 0.5]
    return [2**-24 if mode == "plus" else 1 - 2**-24, mid]


def branch(mode, signs):
    if mode == "left":
        return signs[0]
    if signs[0] != (1 if mode == "plus" else -1):
        raise ValueError("conditional branch unavailable")
    return signs[1]


def scan(job):
    folder, spec = job
    bounds = [0.0, 1.0]
    rows = []
    for arm in arms(spec):
        mid = sum(bounds) / 2
        row = execute((folder, arm, thresholds(spec[0], mid)))
        sign = branch(spec[0], row[2]["hand"][0, 3:5])
        bounds[int(sign < 0)] = mid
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
        if row["law"] != law.TAGS[arm[-1]] or info["level"] != 0:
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
