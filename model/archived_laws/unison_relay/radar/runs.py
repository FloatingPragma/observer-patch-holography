"""A responsive scatterer using only conditioned input draws, no rule changes."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import sys

import numpy as np

from ...unison_reply import packet, records
from .. import law
from ..echo import clock
from ..exchange import bearing_runs as base

HERE = Path(__file__).parent
BOOK, DATA = HERE / "receipts.json", HERE / "returns.npz"
SEED = 202612210
N = 192
END = 36
SITES = (4, 14, 11)
OPTIONS = {4: (14, 3, 4), 14: (4, 16, 17), 11: (19, 9, 10)}
PAIRS = base.PAIRS
INCIDENT = [[e for e, p in enumerate(PAIRS) if x in p] for x in range(20)]


def cases():
    for t in SITES:
        for g in range(2, 7):
            for s in (-1, 0, 1):
                for mode in ("both", "A", "B"):
                    yield f"control-{t}-{g}-{s + 1}-{mode}", 0, t, g, s, mode
    for n in range(1, N + 1):
        rng = np.random.default_rng([SEED, n, 2])
        t = SITES[int(rng.integers(3))]
        g = 5 + int(rng.integers(2))
        s = 2 * int(rng.integers(2)) - 1
        yield str(n), n, t, g, s, "both"


class Opening:
    def __init__(self, n, t, g, s, mode):
        self.rng = np.random.default_rng([SEED, n, 1])
        self.t, self.g, self.s, self.mode = t, g, s, mode
        self.turn = 0
        self.sink, self.a, self.b = OPTIONS[t]
        self.targets = [sum(PAIRS[e]) - t for e in (self.a, self.b)]

    def integers(self, top, *, size):
        if (top, size) != (7, 20):
            raise ValueError("opening")
        loads = np.ones(20, int)
        loads[[1, 2, self.t, self.sink]] += [-self.s, self.s, 1, -1]
        return np.array([0, 1, 6])[loads]

    def permutation(self, n):
        if n != 20:
            raise ValueError("ballots")
        return np.array(base.acquire.RANK)

    def normal(self, *, size):
        x = self.rng.normal(size=size)

        def favor(e, site, yes):
            a, b = PAIRS[e]
            if site not in (a, b):
                raise ValueError("invalid incident offer")
            if (x[0, e] > x[1, e]) != ((a == site) == yes):
                x[:, e] = x[::-1, e].copy()

        if size == (2, 30):
            self.turn += 1
            if self.turn > END:
                return x
            for e in INCIDENT[self.sink]:
                favor(e, self.sink, False)
            if self.turn <= self.g:
                for e in INCIDENT[self.t]:
                    move = self.turn == self.g and (
                        (e == self.a and self.mode != "B")
                        or (e == self.b and self.mode != "A")
                    )
                    favor(e, self.t, not move)
            if self.turn >= self.g:
                for p in self.targets:
                    for e in INCIDENT[p]:
                        if self.turn == self.g and self.t in PAIRS[e]:
                            continue
                        favor(e, p, True)
            if self.turn == 1:
                mean = x.mean(0)
                z = np.sign(x[0] - x[1]) * np.pi * np.sqrt(2)
                return np.stack((mean + z, mean - z))
        elif size == 30:
            if self.turn == self.g - 1:
                x[self.a] = 0
                x[self.b] = (0.001 if self.t == PAIRS[self.b][0] else -0.001) / np.sqrt(
                    3
                )
        elif size != (12, 4):
            raise ValueError("meter")
        return x


def execute(job):
    folder, (key, *params) = job

    def draw(seed):
        if seed == SEED:
            return Opening(*params)
        if seed == [SEED, 638]:
            return np.random.default_rng([SEED, params[0], 0])
        raise ValueError("stream")

    a = law.settle(0, SEED, folder, source=draw)
    b = law.simulate(0, SEED, late=True, source=draw)
    full = packet.full_digest(a)
    if a[0] != b[0] or full != packet.full_digest(b):
        raise ValueError("service order")
    law.audit(*a)
    i, t, h, first = law.deliver(*a, 0)
    seals = [first]
    for j in range(1, 20):
        info, tape, hand, seal = law.deliver(*a, j)
        if info != i or "seed" in i or first["active_sha256"] != seal["active_sha256"]:
            raise ValueError("disagreement")
        for name in t:
            np.testing.assert_array_equal(t[name], tape[name], strict=True)
        np.testing.assert_array_equal(hand, h, strict=True)
        seals.append(seal)
    return (
        key,
        dict(full=full, writes=len(h), seals=seals),
        dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t),
    )


def pins():
    return dict(
        seed=SEED,
        previous=base.pins(),
        files={k: packet.digest(HERE / k) for k in ("runs.py", "PLAN.md")},
    )


def generate(repo):
    rows, arrays = {}, {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=5) as pool:
        for name, row, arm in pool.map(execute, [(folder, c) for c in cases()]):
            rows[name] = row
            arrays.update({name + "_" + k: v for k, v in arm.items()})
            if len(rows) % 50 == 0:
                print(len(rows), flush=True)
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    rows = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or list(rows) != [
        v[0] for v in cases()
    ]:
        raise ValueError("receipt")
    with np.load(DATA, allow_pickle=False) as f:
        for name, row in rows.items():
            i, t, h = packet.unpack(f, name)
            sig = clock.commitment(i, t, h)
            if (
                row["writes"] != len(h)
                or len(row["seals"]) != 20
                or any(
                    s["receiver"] != j
                    or s["active_sha256"] != sig
                    or s["last_repair"] != len(h)
                    or s["last_receipt"] + 1 != s["seal"]
                    for j, s in enumerate(row["seals"])
                )
            ):
                raise ValueError("seals")
            records.verify(i, t, h)
            yield name, (i, t, h)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
