"""Two independent switches. Relay chooses the order, transfers and settlement."""

from itertools import product
import json
from pathlib import Path
import sys
import numpy as np

from ...unison_reply import packet
from .. import law
from ..belt import runs as belt
from . import runs

HERE = runs.HERE
DATA, BOOK = HERE / "round.npz", HERE / "round_receipts.json"
OUT = (1, 0, 4, 7, 17, 12)
BACK = (12, 11, 10, 15, 5, 1)
SEED = 202612201
PAIRS = [tuple(sorted(p)) for p in belt.PAIRS]


def cases():
    for a, b in product((0, 1), repeat=2):
        yield f"{a}-{b}", a, b


def start_edge(route):
    return PAIRS.index(tuple(sorted(route[:2])))


class Inputs:
    def __init__(self, a, b):
        self.send, self.reply = a, b
        self.rng = np.random.default_rng(SEED)
        self.turn = 0

    def integers(self, top, *, size):
        if (top, size) != (7, 20):
            raise ValueError("preparation")
        initial = np.ones(20, dtype=int)
        initial[1], initial[9] = 0, 6
        return initial

    def permutation(self, n):
        high = OUT[1:-1] + BACK[1:-1]
        order = list(high) + [i for i in range(n) if i not in high + (1, 12)] + [1, 12]
        return n - 1 - np.argsort(order)

    def normal(self, *, size):
        x = self.rng.normal(size=size)
        if size == 30 and self.turn in (1, 2):
            path = OUT if self.turn == 1 else BACK
            e = start_edge(path)
            x[e] = -12.0 if PAIRS[e][0] == path[0] else 12.0
        if size != (2, 30):
            return x
        self.turn += 1
        if self.turn > 3:
            return x
        if self.turn == 1:
            path, go = (1,), False
        elif self.turn == 2:
            path, go = OUT, self.send
        else:
            path, go = BACK, self.reply
        wanted = {tuple(sorted((a, b))): a for a, b in zip(path, path[1:])}
        for e, (a, b) in enumerate(PAIRS):
            if (a, b) in wanted:
                high = wanted[a, b]
                if e == start_edge(path) and not go:
                    high = path[1]
            elif 9 in (a, b):
                high = 9
            elif a in path or b in path:
                high = b if a in path else a
            else:
                continue
            if (x[0, e] > x[1, e]) != (a == high):
                x[:, e] = x[::-1, e].copy()
        if self.turn == 1:
            z = np.sign(x[0] - x[1]) * np.pi * np.sqrt(2)
            x = np.stack((x.mean(0) + z, x.mean(0) - z))
        return x


def pins():
    return dict(
        previous=runs.pins(),
        seed=SEED,
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "ROUND_PLAN.md"),
    )


def execute(folder, a, b):
    def draw(seed):
        if seed == SEED:
            return Inputs(a, b)
        if seed == [SEED, 638]:
            return np.random.default_rng(seed)
        raise ValueError("unknown stream")

    first = law.settle(0, SEED, folder, source=draw)
    other = law.simulate(0, SEED, late=True, source=draw)
    full = packet.full_digest(first)
    if first[0] != other[0] or packet.full_digest(other) != full:
        raise ValueError("order")
    law.audit(*first)
    i, t, h, s = law.deliver(*first, 0)
    if "seed" in i:
        raise ValueError("private seed")
    seals = [s]
    for receiver in range(1, 20):
        j, u, g, z = law.deliver(*first, receiver)
        if j != i or s["active_sha256"] != z["active_sha256"]:
            raise ValueError("different delivery")
        np.testing.assert_array_equal(h, g, strict=True)
        for channel in t:
            np.testing.assert_array_equal(t[channel], u[channel], strict=True)
        seals.append(z)
    return dict(writes=len(h), full=full, seals=seals), dict(
        info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t
    )


def generate(repo):
    before = pins()
    rows, arrays = {}, {}
    with packet.collider(repo) as folder:
        for key, a, b in cases():
            rows[key], values = execute(folder, a, b)
            arrays.update({key + "_" + k: v for k, v in values.items()})
    if before != pins():
        raise ValueError("changed inputs")
    packet.save(BOOK, DATA, dict(**before, cases=rows), arrays)
    print({k: r["writes"] for k, r in rows.items()})


def load():
    yield from runs.deliveries(BOOK, DATA, pins(), cases())


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
