"""Fresh outcomes after a fixed first write. No change to the settlement code."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import gzip
import json
import sys
import numpy as np
from ..unison_reply import packet
from ..unison_knot import runs
from . import law, acquire as A, cone_runs as C
from .signal_mean import SEED, SITE

N = 192
HERE = A.HERE
name = A.name


class Offers:
    def __init__(self, k):
        self.first = np.random.default_rng(SEED)
        self.later = np.random.default_rng([202612800, k, 0])
        self.integers = self.first.integers
        self.permutation = self.first.permutation

    def normal(self, *, size):
        if self.first is None:
            return self.later.normal(size=size)
        x = self.first.normal(size=size)
        if size == (12, 4):
            self.first = None
        return x


class Hands:
    def __init__(self, k):
        self.first = np.random.default_rng([SEED, 638])
        self.later = np.random.default_rng([202612800, k, 1])

    def random(self, n):
        if self.first is None:
            return self.later.random(n)
        x = self.first.random(n)
        self.first = None
        return x


def execute(job):
    folder, arm, ray = job
    k, pol = arm
    key = name(arm)
    seed = SEED

    def source(s):
        if s == SEED:
            return Offers(k)
        if s == [SEED, 638]:
            return Hands(k)
        raise ValueError("stream")

    def analyser(write, home):
        if write == 1 and home == SITE:
            return ray

    actual = law.settle(0, seed, folder, source=source, instrument=analyser)
    replay = law.simulate(0, seed, source=source, instrument=analyser, late=True)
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

    meta = dict(
        probe=None,
        law=actual[0]["law"],
        info=info,
        full=full,
        seals=seals,
        terminal=terminal.tolist(),
    )
    return key, meta, dict(hand=hand, **tape)


def pins(phase):
    return dict(
        phase=phase,
        prior=C.pins("axis"),
        files={
            k: packet.digest(HERE / k)
            for k in (
                "SIGNAL_PLAN.md",
                "signal_mean.py",
                "signal_mean.json",
                "signal_runs.py",
                "axis.json.gz",
            )
        },
    )


def arms(phase):
    if phase != "signal":
        raise ValueError("phase")
    for k in range(N):
        for pol in (1, -1):
            yield k, pol


def batch(folder, pool, phase):
    i, t, _ = C.originals()[SEED]
    rays = C.aligned(i, t, SITE)
    yield from pool.map(
        execute,
        [(folder, arm, rays[int(arm[1] < 0)]) for arm in arms(phase)],
        chunksize=3,
    )


def paths(phase):
    return HERE / (phase + ".json.gz"), HERE / (phase + ".npz")


def generate(repo, phase="signal"):
    book, path = paths(phase)
    meta = pins(phase)
    rows = {}
    parts = {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=3) as pool:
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


def load(phase="signal"):
    book, path = paths(phase)
    header = json.loads(gzip.decompress(book.read_bytes()))
    rows = header.pop("cases")
    specs = list(arms(phase))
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
