"""Opening pulses, path switches and both together on L1 start 914."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import gzip
import json
import sys
import numpy as np
from ....unison_reply import packet
from ... import law
from ..refinement import acquire as A, later
from . import acquire as W, matched, paths as P

SEED = 202612914
LINKS = (78, 80, 40, 44, 105)
name = A.name
paths = W.paths


class Inputs(later.Exchange):
    def __init__(self, case):
        seed, e, sign, start, cut = case
        super().__init__((seed, 0, e, sign))
        self.switch = ([78] if start else []) + ([cut] if cut else [])

    def normal(self, *, size):
        x = super().normal(size=size)
        if size == (2, 120) and self.writes == 5:
            for k in self.switch:
                x[:, k] = x[::-1, k].copy()
        return x


class Hand(matched.Hand):
    def __init__(self, arm, mask):
        super().__init__((SEED, 0, -1, 0), mask)
        self.offers = Inputs(arm)


def pins(phase):
    return dict(
        phase=phase,
        prior=P.pins("paths"),
        protocol=packet.digest(W.HERE / "COMPOSE_PLAN.md"),
        driver=packet.digest(Path(__file__)),
        reference=packet.digest(P.BOOK),
    )


def arms(phase):
    if phase != "crossed":
        raise ValueError("phase")
    for start in (0, 1):
        for e in (4, 54):
            for sign in (-1, 1):
                yield (SEED, e, sign, start, 0)
        for k in LINKS[1:]:
            yield (SEED, -1, 0, start, k)


def batch(folder, pool, phase):
    mask = P.controls()[SEED][2] != 0
    yield from pool.map(execute, [(folder, arm, mask) for arm in arms(phase)])


def execute(job):
    folder, arm, mask = job
    key = name(arm)
    n = 80
    opening = arm[0]
    f = Hand(arm, mask)
    g = Hand(arm, mask)
    actual = law.settle(1, opening, folder, source=f.source, instrument=f.instrument)
    replay = law.simulate(
        1, opening, source=g.source, instrument=g.instrument, late=True
    )
    full = packet.full_digest(actual)
    if full != packet.full_digest(replay) or actual[0] != replay[0]:
        raise ValueError(("schedule", key))
    law.audit(*actual)
    info, tape, hand, seal = law.deliver(*actual, 0)
    for sites, signs in zip(f.trace, hand, strict=True):
        np.testing.assert_array_equal(sites, np.flatnonzero(signs))
    if "seed" in info:
        raise ValueError("private data")
    seals = [seal]
    for site in range(1, n):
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
    terminal = actual[2]["hand"][actual[2]["seal"] - 1, np.arange(n)]

    meta = dict(
        probe=None,
        law=actual[0]["law"],
        info=info,
        full=full,
        seals=seals,
        terminal=terminal.tolist(),
    )
    return key, meta, dict(hand=hand, **tape)


def generate(repo, phase="crossed"):
    book, path = paths(phase)
    meta = pins(phase)
    rows = {}
    parts = {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=4) as pool:
        for key, row, tape in batch(folder, pool, phase):
            rows[key] = row
            for label, array in tape.items():
                parts.setdefault(label, []).append(array)
            if len(rows) % 4 == 0:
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


def load(phase="crossed"):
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
        if row["law"] != law.LAW or info["level"] != 1:
            raise ValueError("wrong law or level")
        stop = start + info["passes"]
        tape = {k: v[start:stop] for k, v in data.items()}
        h = tape.pop("hand")
        A.verify(row, tape, h)
        yield arm, (info, tape, h)
        start = stop
    if any(len(v) != start for v in data.values()):
        raise ValueError("surplus rows")


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
