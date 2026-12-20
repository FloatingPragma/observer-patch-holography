"""Fixed-histogram permutations of the L1 opening. Run through all 80 seals."""

from concurrent.futures import ProcessPoolExecutor
import gzip
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

from ....unison_reply import packet
from ... import law
from ..refinement import acquire, read
from . import fresh, seats

HERE = Path(__file__).parent
BOOK, DATA = fresh.paths("reservoir")
SEED = seats.SEED
POSITIONS = (9, 5, 21, 33, 69)
ARMS = tuple(product(POSITIONS, (0, 1), (0, 1), (0, 1)))


class Opening(seats.Opening):
    def __init__(self, arm):
        super().__init__((0, *arm[1:]))
        self.position = arm[0]

    def integers(self, high, *, size):
        draws = super().integers(high, size=size)
        if tuple(np.flatnonzero(draws == 0)[:4]) != POSITIONS[1:]:
            raise ValueError("different reservoir")
        i = self.position
        draws[9], draws[i] = draws[i], draws[9]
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
        parent=seats.pins(),
        positions=list(POSITIONS),
        files={
            p.name: packet.digest(p)
            for p in (HERE / "RESERVOIR.md", Path(__file__), seats.BOOK, seats.DATA)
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
    original, ref, h = base
    loads = original["initial_loads"].copy()
    i = arm[0]
    loads[9], loads[i] = loads[i], loads[9]
    # Reuse the complete first-write check with the permuted opening
    # and no further deletion. All slots, paired words and offers must match.
    expected = dict(original, initial_loads=loads)
    seats.check_opening((expected, ref, h), (0, *arm[1:]), info, tape)
    np.testing.assert_array_equal(read.words(info)[0, :, 0] // 27, loads)
    # Both centres compare with each other before their endpoint visit.
    # The endpoints have no previous encounter on this opening.
    visits = tape["lab"][0]
    np.testing.assert_array_equal(visits[[9, 11], :2], [[11, 37], [9, 8]])
    np.testing.assert_array_equal(visits[[37, 8], 0], [9, 11])


def load():
    raw = json.loads(gzip.decompress(BOOK.read_bytes()))
    rows = raw.pop("cases")
    if raw != dict(**pins(), file=packet.digest(DATA)) or list(rows) != list(
        map(fresh.name, ARMS)
    ):
        raise ValueError("protocol")
    key = (SEED, 0, -1, 0)
    base = dict(fresh.load())[key]
    earlier = json.loads(gzip.decompress(seats.BOOK.read_bytes()))["cases"]
    for arm in ARMS[:8]:
        if rows[fresh.name(arm)] != earlier[fresh.name((0, *arm[1:]))]:
            raise ValueError("single at 9 changed")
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
