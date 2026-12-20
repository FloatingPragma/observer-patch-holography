"""Two first-load preparations and three independent L1 offer reversals."""

from concurrent.futures import ProcessPoolExecutor
import gzip
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

from ....unison_loom import reader
from ....unison_reply import front, packet
from ... import law
from ..refinement import acquire, read
from . import fresh

HERE = Path(__file__).parent
BOOK, DATA = HERE / "seats.json.gz", HERE / "seats.npz"
SEED = 202612929
SITES = (37, 9, 11, 8)
EDGES = (63, 7, 61)
ARMS = tuple(product((0, 1), repeat=4))


class Opening:
    def __init__(self, arm):
        self.rng = np.random.default_rng(SEED)
        self.permutation = self.rng.permutation
        self.vacancy = arm[0]
        self.swap = [e for e, flag in zip(EDGES, arm[1:], strict=True) if flag]
        self.first = True

    def integers(self, high, *, size):
        draws = self.rng.integers(high, size=size)
        if high != 7 or size != 80 or draws[9] != 3:
            raise ValueError("opening changed")
        if self.vacancy:
            draws[9] = 0
        return draws

    def normal(self, *, size):
        draws = self.rng.normal(size=size)
        if self.first:
            if size != (2, 120):
                raise ValueError("first offers")
            draws[:, self.swap] = draws[::-1, self.swap].copy()
            self.first = False
        return draws


def source(arm):
    def stream(seed):
        if seed == SEED:
            return Opening(arm)
        if seed == [SEED, 638]:
            return np.random.default_rng(seed)
        raise ValueError("stream")

    return stream


def pins():
    return dict(
        seed=SEED,
        hand_seed=[SEED, 638],
        sites=list(SITES),
        contacts=list(EDGES),
        parent=fresh.pins("fresh"),
        fresh=[packet.digest(p) for p in fresh.paths("fresh")],
        files={
            p.name: packet.digest(p)
            for p in (HERE / "DESIGN.md", Path(__file__), Path(law.__file__))
        },
    )


def execute(job):
    folder, arm = job
    actual = law.settle(1, SEED, folder, source=source(arm))
    replay = law.simulate(1, SEED, late=True, source=source(arm))
    full = packet.full_digest(actual)
    if actual[0] != replay[0] or full != packet.full_digest(replay):
        raise ValueError(("schedule", arm))
    law.audit(*actual)
    info, tape, h, first = law.deliver(*actual, 0)
    seals = [first]
    for site in range(1, 80):
        i, t, g, seal = law.deliver(*actual, site)
        if (
            i != info
            or seal["active_sha256"] != first["active_sha256"]
            or set(t) != set(tape)
            or not np.array_equal(h, g)
            or any(not np.array_equal(tape[k], t[k]) for k in t)
        ):
            raise ValueError(("delivery", arm, site))
        seals.append(seal)
    terminal = actual[2]["hand"][actual[2]["seal"] - 1, np.arange(80)]
    row = dict(
        probe=None,
        law=actual[0]["law"],
        info=info,
        full=full,
        seals=seals,
        terminal=terminal.tolist(),
    )
    return fresh.name(arm), row, dict(hand=h, **tape)


def generate(repo):
    meta = pins()
    rows, parts = {}, {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=4) as pool:
        for key, row, tape in pool.map(execute, [(folder, arm) for arm in ARMS]):
            rows[key] = row
            for label, data in tape.items():
                parts.setdefault(label, []).append(data)
    if pins() != meta:
        raise ValueError("inputs changed")
    arrays = {k: np.concatenate(v) for k, v in parts.items()}
    if BOOK.exists() or DATA.exists():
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
        book = dict(**meta, file=packet.digest(DATA), cases=rows)
        BOOK.write_bytes(
            gzip.compress(json.dumps(book, separators=(",", ":")).encode(), mtime=0)
        )


def check_opening(base, arm, info, tape):
    ordinary, ref, _ = base
    for k in ("level", "faces", "neighbors", "partners", "ballots"):
        if info[k] != ordinary[k]:
            raise ValueError(("opening", k))
    loads = ordinary["initial_loads"].copy()
    loads[9] -= arm[0]
    np.testing.assert_array_equal(loads, info["initial_loads"])
    visits = tape["lab"][0]
    np.testing.assert_array_equal(visits, ref["lab"][0])
    expected = np.stack([ref[k][0] for k in ("lo", "hi")])
    for e, flip in zip(EDGES, arm[1:], strict=True):
        if flip:
            expected[:, e] = expected[::-1, e].copy()
    np.testing.assert_array_equal(expected, [tape["lo"][0], tape["hi"][0]])
    # Reconstruct both comparison words in each appointment from the offers.
    index = {tuple(pair): e for e, pair in enumerate(reader.layout(info).pair)}
    words = read.words(info)[0]
    for a, b in front._contacts(visits):
        e = index[a, b]
        x, y = loads[a], loads[b]
        n = x + y
        u = n // 2 + (n % 2) * int(expected[0, e] > expected[1, e])
        v = n - u
        if (
            words[a, list(visits[a]).index(b)] != 27 * x + 9 * y + 3 * u + v
            or words[b, list(visits[b]).index(a)] != 27 * y + 9 * x + 3 * v + u
        ):
            raise ValueError(("word", arm, e))
        loads[a], loads[b] = u, v


def load():
    raw = json.loads(gzip.decompress(BOOK.read_bytes()))
    rows = raw.pop("cases")
    if raw != dict(**pins(), file=packet.digest(DATA)) or list(rows) != list(
        map(fresh.name, ARMS)
    ):
        raise ValueError("protocol")
    key = (SEED, 0, -1, 0)
    base = dict(fresh.load())[key]
    earlier = json.loads(gzip.decompress(fresh.paths("fresh")[0].read_bytes()))
    if rows[fresh.name(ARMS[0])] != earlier["cases"][fresh.name(key)]:
        raise ValueError("ordinary receipt changed")
    with np.load(DATA, allow_pickle=False) as f:
        arrays = dict(f)
    start = 0
    for arm in ARMS:
        row = rows[fresh.name(arm)]
        info = row["info"]
        if row["law"] != law.LAW or info["passes"] < 1:
            raise ValueError("law or opening")
        stop = start + info["passes"]
        tape = {k: v[start:stop] for k, v in arrays.items()}
        h = tape.pop("hand")
        acquire.verify(row, tape, h)
        check_opening(base, arm, info, tape)
        np.testing.assert_array_equal(
            tape["view"], (h != 0)[:, :, None] * law.TEST[np.arange(80) % 2]
        )
        if arm == ARMS[0]:
            np.testing.assert_array_equal(h, base[2], strict=True)
            for k in base[1]:
                np.testing.assert_array_equal(tape[k], base[1][k], strict=True)
        yield arm, (info, tape, h)
        start = stop
    if any(len(v) != start for v in arrays.values()):
        raise ValueError("surplus writes")


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
    print("active writes", sum(len(h) for _, (_, _, h) in load()))
