"""Reverse the ordering of three offer pairs. All choices reach consent."""

from itertools import product

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import gzip
import json
import sys
import numpy as np

from ...unison_reply import packet
from ...unison_knot import runs
from .. import law, acquire as A
from ..crossing.forecast import SEED

HERE = Path(__file__).parent
name = A.name
EDGES = (10, 9, 20)


class Offers:
    def __init__(self, arm):
        self.base = np.random.default_rng(SEED)
        self.integers = self.base.integers
        self.permutation = self.base.permutation
        self.arm = arm
        self.writes = 0

    def normal(self, *, size):
        x = self.base.normal(size=size)
        if size == (2, 30):
            self.writes += 1
            if self.writes == 2:
                for a, k in zip(self.arm, EDGES, strict=True):
                    if a:
                        x[:, k] = x[::-1, k].copy()
        elif size != (12, 4):
            raise ValueError("unknown channel")
        return x


def execute(job):
    folder, arm = job
    key = name(arm)

    def source(seed):
        if seed == SEED:
            return Offers(arm)
        if seed == [SEED, 638]:
            return np.random.default_rng(seed)
        raise ValueError("stream")

    actual = law.settle(0, SEED, folder, source=source)
    replay = law.simulate(0, SEED, source=source, late=True)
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
        prior=A.pins("test"),
        files={
            k: packet.digest(HERE / k)
            for k in (
                "PLAN.md",
                "acquire.py",
                "../fit.npz",
                "../crossing/forecast.py",
                "../../unison_knot/memory.py",
                "../../unison_knot/runs.py",
            )
        },
    )


def arms(phase):
    if phase != "response":
        raise ValueError("unknown intervention")
    return product((0, 1), repeat=3)


def batch(folder, pool, phase):
    yield from pool.map(execute, [(folder, arm) for arm in arms(phase)])


def paths(phase):
    return HERE / (phase + ".json.gz"), HERE / (phase + ".npz")


def generate(repo, phase="response"):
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


def load(phase="response"):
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
