"""Pinned full Latch runs and controlled thresholds at the first 8–18 crossing."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import sys
import gzip

import numpy as np

from ...unison_knot import runs
from ...unison_reply import packet
from .. import acquire as A, law
from .forecast import SETTINGS, SEED, HERE, bases, settings, delivery, forecast

name = A.name
STEPS = 18


class Detector:
    def __init__(self, probe, site, condition):
        self.rng = np.random.default_rng([SEED, 638])
        self.probe = probe
        self.site = site
        self.condition = condition

    def random(self, n):
        u = self.rng.random(n)
        if self.probe is not None:
            if n != 6:
                raise ValueError("unexpected detector slots")
            if self.condition:
                u[4] = (1 if self.condition == 1 else 15) / 16
            u[4 if self.site == 8 else 5] = self.probe
            self.probe = None
        return u


def execute(arm, folder, config, probe):
    key = name(arm)
    a, b, site, cond = config

    def source(seed):
        if seed == [SEED, 638]:
            return Detector(probe, site, cond)
        if seed != SEED:
            raise ValueError("stream")
        return np.random.default_rng(seed)

    def instrument(write, site):
        if write == 1:
            return {8: a, 18: b}.get(site)

    actual = law.settle(0, SEED, folder, source=source, instrument=instrument)
    replay = law.simulate(0, SEED, source=source, instrument=instrument, late=True)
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

    if list(np.flatnonzero(hand[0])) != [0, 3, 4, 6, 8, 18] or (
        cond and hand[0, 8] != cond
    ):
        raise ValueError(("first read", key))
    meta = dict(
        probe=probe,
        law=actual[0]["law"],
        info=info,
        full=full,
        seals=seals,
        terminal=terminal.tolist(),
    )
    return key, meta, dict(hand=hand, **tape)


def arms():
    for mode, j in SETTINGS:
        for k in range(STEPS):
            yield mode, j, k


def scan(job):
    folder, mode, j, config = job
    b = [0.0, 1.0]
    data = []
    for k in range(STEPS):
        mid = sum(b) / 2
        row = execute((mode, j, k), folder, config, mid)
        data.append(row)
        b[int(row[2]["hand"][0, config[2]] < 0)] = mid
    return data


def batch(folder, pool, phase):
    if phase != "crossing" or forecast() != json.loads(
        (HERE / "forecast.json").read_bytes()
    ):
        raise ValueError("prediction or arm")
    i, t, _ = delivery()
    pair = bases(i, t)
    for rows in pool.map(
        scan, [(folder, m, j, settings(pair, m, j)) for m, j in SETTINGS]
    ):
        yield from rows


def pins(phase):
    return dict(
        phase=phase,
        prior=A.pins("test"),
        files={
            k: packet.digest(HERE / k)
            for k in (
                "experiment.py",
                "PLAN.md",
                "forecast.py",
                "forecast.json",
                "../../unison_knot/predict.py",
                "../../unison_knot/memory.py",
                "../../unison_knot/runs.py",
                "../../unison_reply/front.py",
                "../../chime/ports.py",
                "../fit.npz",
            )
        },
    )


def paths(phase):
    return HERE / (phase + ".json.gz"), HERE / (phase + ".npz")


def generate(repo, phase="crossing"):
    book, path = paths(phase)
    meta = pins(phase)
    rows = {}
    parts = {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=5) as pool:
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


def load(phase="crossing"):
    book, path = paths(phase)
    header = json.loads(gzip.decompress(book.read_bytes()))
    rows = header.pop("cases")
    specs = list(arms())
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
        if row["law"] != law.LAW or info["level"] != 0:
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
    generate(Path(sys.argv[1]))
