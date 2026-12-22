"""Simultaneous threshold scans on two hands of the ordinary L1 opening."""

from concurrent.futures import ProcessPoolExecutor
import gzip
import json
from pathlib import Path
import sys

import numpy as np

from ....unison_reply import packet
from ... import law
from ..refinement import acquire, read as records
from ..windows import held
from . import predict

SEED = 202612922
SITES = [24, 62]
STEPS = 22
HERE = predict.HERE
BOOK, DATA = HERE / "receipts.json.gz", HERE / "records.npz"


def pins():
    return dict(
        seed=SEED,
        sites=SITES,
        steps=STEPS,
        held=[packet.digest(p) for p in held.paths("held")],
        files={
            p.name: packet.digest(p)
            for p in (
                HERE / "PLAN.md",
                HERE / "predict.py",
                Path(__file__),
                predict.FILE,
            )
        },
    )


def inputs():
    base = dict(held.load())[SEED, 0, -1, 0]
    info, tape, hand = base
    words = records.words(info)[0]
    np.testing.assert_array_equal(words[SITES], [[22, 40, 40], [58, 40, 40]])
    np.testing.assert_array_equal(tape["lab"][0, SITES, 0], SITES[::-1])
    ask = np.flatnonzero(law.trigger(words))
    np.testing.assert_array_equal(ask, np.flatnonzero(hand[0]))
    rays = np.asarray(predict.settings())
    if rays.shape != (4, 2, 5) or np.any(rays[:, :, 3:] != 0):
        raise ValueError("expected four pairs of triplet analysers")
    np.testing.assert_allclose(np.linalg.norm(rays, axis=2), 1, rtol=0, atol=1e-11)
    return base, ask, rays


class Probe:
    def __init__(self, ask, midpoint):
        self.rng = np.random.default_rng([SEED, 638])
        self.ask = ask
        self.midpoint = midpoint

    def random(self, size):
        draws = self.rng.random(size)
        if self.midpoint is not None:
            if size != len(self.ask):
                raise ValueError("first mask")
            slots = np.searchsorted(self.ask, SITES)
            np.testing.assert_array_equal(self.ask[slots], SITES)
            draws[slots] = self.midpoint
            self.midpoint = None
        return draws


def controls(ask, rays, midpoint):
    def source(seed):
        if seed == SEED:
            return np.random.default_rng(seed)
        if seed == [SEED, 638]:
            return Probe(ask, midpoint)
        raise ValueError("stream")

    def instrument(write, site):
        if write == 1 and site in SITES:
            return rays[SITES.index(site)]
        return None

    return dict(source=source, instrument=instrument)


def execute(folder, ask, rays, midpoint):
    options = controls(ask, rays, midpoint)
    actual = law.settle(1, SEED, folder, **options)
    replay = law.simulate(1, SEED, late=True, **options)
    full = packet.full_digest(actual)
    if full != packet.full_digest(replay) or actual[0] != replay[0]:
        raise ValueError("alternate order")
    law.audit(*actual)
    info, tape, hand, seal = law.deliver(*actual, 0)
    seals = [seal]
    for site in range(1, 80):
        i, t, h, s = law.deliver(*actual, site)
        if (
            info != i
            or s["active_sha256"] != seal["active_sha256"]
            or not np.array_equal(h, hand)
            or set(t) != set(tape)
            or any(not np.array_equal(t[k], tape[k]) for k in t)
        ):
            raise ValueError(("agreement", site))
        seals.append(s)
    terminal = actual[2]["hand"][actual[2]["seal"] - 1, np.arange(80)]
    row = dict(
        info=info,
        law=actual[0]["law"],
        full=full,
        seals=seals,
        terminal=terminal.tolist(),
        probe=midpoint.tolist(),
    )
    return row, dict(hand=hand, **tape)


def verify(base, rays, row, arrays):
    i, t, h = base
    info = row["info"]
    tape = dict(arrays)
    hand = tape.pop("hand")
    if row["law"] != law.LAW or set(tape) != set(t):
        raise ValueError("law or channels")
    for k in ("level", "faces", "neighbors", "partners", "initial_loads", "ballots"):
        if info[k] != i[k]:
            raise ValueError("opening mismatch")
    np.testing.assert_array_equal(records.words(info)[0], records.words(i)[0])
    for label in ("lo", "hi", "lab", "close", "rate"):
        np.testing.assert_array_equal(tape[label][0], t[label][0], strict=True)
    np.testing.assert_array_equal(abs(hand[0]), abs(h[0]))
    other = np.ones(80, bool)
    other[SITES] = False
    np.testing.assert_array_equal(hand[0, other], h[0, other])
    native = law.TEST[np.arange(80) % 2]
    expected = (hand != 0)[:, :, None] * native
    expected[0, SITES] = rays
    np.testing.assert_array_equal(tape["view"], expected)
    acquire.verify(row, tape, hand)


def narrow(bounds, row, arrays):
    mid = bounds.mean(axis=1)
    np.testing.assert_array_equal(mid, row["probe"])
    signs = arrays["hand"][0, SITES]
    if not np.all(np.isin(signs, (-1, 1))):
        raise ValueError("missing paired read")
    # A plus means the draw is below the threshold.
    bounds[np.arange(2), (signs < 0).astype(int)] = mid


def scan(job):
    folder, ask, rays = job
    bounds = np.array([[0.0, 1.0], [0.0, 1.0]])
    rows = []
    for _ in range(STEPS):
        row, arrays = execute(folder, ask, rays, bounds.mean(axis=1))
        narrow(bounds, row, arrays)
        rows.append((row, arrays))
    return rows


def generate(repo):
    meta = pins()
    base, ask, settings = inputs()
    rows, parts = [], {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=4) as pool:
        jobs = [(folder, ask, rays) for rays in settings]
        for s, cases in enumerate(pool.map(scan, jobs)):
            for j, (row, arrays) in enumerate(cases):
                verify(base, settings[s], row, arrays)
                rows.append(dict(setting=s, step=j, **row))
                for k, v in arrays.items():
                    parts.setdefault(k, []).append(v)
            print(len(rows), "settled", flush=True)
    if pins() != meta:
        raise ValueError("inputs changed")
    arrays = {k: np.concatenate(v) for k, v in parts.items()}
    if DATA.exists() or BOOK.exists():
        with np.load(DATA, allow_pickle=False) as saved:
            if set(saved.files) != set(arrays):
                raise ValueError("channels")
            for k, v in arrays.items():
                np.testing.assert_array_equal(saved[k], v, strict=True)
        if json.loads(gzip.decompress(BOOK.read_bytes())) != dict(
            **meta, file=packet.digest(DATA), cases=rows
        ):
            raise ValueError("receipt changed")
    else:
        np.savez_compressed(DATA, **arrays)
        data = dict(**meta, file=packet.digest(DATA), cases=rows)
        BOOK.write_bytes(
            gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0)
        )


def read():
    header = json.loads(gzip.decompress(BOOK.read_bytes()))
    rows = header.pop("cases")
    if header != dict(**pins(), file=packet.digest(DATA)) or len(rows) != 4 * STEPS:
        raise ValueError("receipt or protocol")
    base, ask, settings = inputs()
    bounds = np.tile([0.0, 1.0], (4, 2, 1))
    with np.load(DATA, allow_pickle=False) as saved:
        data = dict(saved)
    start = 0
    for idx, row in enumerate(rows):
        s, j = divmod(idx, STEPS)
        if (row["setting"], row["step"]) != (s, j):
            raise ValueError("scan order")
        stop = start + row["info"]["passes"]
        arrays = {k: v[start:stop] for k, v in data.items()}
        verify(base, settings[s], row, arrays)
        mid = bounds[s].mean(axis=1)
        narrow(bounds[s], row, arrays)
        opts = controls(ask, settings[s], mid)
        replay = law.simulate(1, SEED, late=True, **opts)
        if packet.full_digest(replay) != row["full"]:
            raise ValueError("settlement replay")
        for label, v in replay[1].items():
            np.testing.assert_array_equal(v, arrays[label], strict=True)
        np.testing.assert_array_equal(
            replay[2]["hand"][: stop - start], arrays["hand"], strict=True
        )
        start = stop
    if any(len(v) != start for v in data.values()):
        raise ValueError("surplus reads")
    return bounds


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
    print(read())
