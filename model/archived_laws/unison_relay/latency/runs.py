"""Late launch and live local hold on the unchanged full Relay sphere."""

from concurrent.futures import ProcessPoolExecutor
from itertools import product
import json
from pathlib import Path
import sys
from unittest.mock import patch
import numpy as np
from ...unison_reply import packet
from .. import law
from ..watch import runs as archive, round_runs as prior

SEED = 202612604
HERE = Path(__file__).parent

PAIRS = prior.PAIRS
ROUTES = {
    "two": (prior.OUT, prior.BACK),
    "radar": ((1, 2, 3, 8, 17, 12), (16, 11, 10, 14, 19, 9)),
}


def edge(a, b):
    return PAIRS.index(tuple(sorted((a, b))))


def cases():
    for mode in ROUTES:
        control = (1,) if mode == "two" else (0, 1)
        for x, y, g, r, s in product((0, 1), (0, 1), (0, 1), control, control):
            yield f"{mode}-{x}{y}{g}{r}{s}", mode, (x, y), g, (r, s)


def loads(mode):
    v = np.ones(20, int)
    v[[p[0] for p in ROUTES[mode]]] = (0, 2)
    if mode == "two":
        v[[8, 19]] = (0, 2)
    return v


class Inputs:
    def __init__(self, case):
        _, self.mode, self.bits, self.through, self.receive = case
        self.paths = ROUTES[self.mode]
        self.rng = np.random.default_rng(SEED)
        self.history = []
        self.turn = 0

    def source(self, seed):
        if seed == SEED:
            return self
        if seed == [SEED, 638]:
            return np.random.default_rng(seed)
        raise ValueError("input stream")

    def integers(self, top, *, size):
        if (top, size) != (7, 20):
            raise ValueError("opening")
        return np.array([0, 1, 6])[loads(self.mode)]

    def permutation(self, n):
        order = [a for path in self.paths for a in path[1:-1]]
        return n - 1 - np.argsort(order + [a for a in range(n) if a not in order])

    def normal(self, *, size):
        x = self.rng.normal(size=size)
        if size == 30 and self.turn == 1:
            v = loads(self.mode)
            for j, (a, b) in enumerate(PAIRS):
                if v[a] != v[b]:
                    x[j] = 0
            for path in self.paths:
                for j, priority in [(edge(*path[:2]), 1), (edge(*path[-2:]), -1)]:
                    a, b = PAIRS[j]
                    if v[a] != v[b]:
                        x[j] = 12 * priority * np.sign(v[a] - v[b])
        if size != (2, 30):
            return x
        self.turn += 1
        if self.turn > 5:
            return x
        if self.turn == 2:
            if not self.history:
                raise ValueError("before commitment")
            return self.send(x)
        # Local hold, using only the previous local word or the opening load.
        v = (
            loads(self.mode)
            if self.turn == 1
            else np.array(self.history[self.turn - 2])
        )
        for j, pair in enumerate(PAIRS):
            for col, a in enumerate(pair):
                if v[a] != 1:
                    error = x[col, j]
                    x[col, j] = 12 * (v[a] - 1)
                    if self.turn >= 3:
                        x[col, j] += error / (1 + abs(error))
        if self.turn == 1:
            z = np.sign(x[0] - x[1]) * np.pi * np.sqrt(2)
            x = np.stack((x.mean(0) + z, x.mean(0) - z))
        return x

    def send(self, x):
        for k, path in enumerate(self.paths):
            for a in path[:-1] if self.mode == "two" else path:
                for j, pair in enumerate(PAIRS):
                    if a in pair:
                        x[pair.index(a), j] = -4 if k == 0 else 4
        if self.mode == "two":
            for j, pair in enumerate(PAIRS):
                for a in (8, 19):
                    if a in pair:
                        x[pair.index(a), j] = -8 if a == 8 else 8
        for k, path in enumerate(self.paths):
            sign = 1 - 2 * k
            for step, (a, b) in enumerate(zip(path, path[1:])):
                j = edge(a, b)
                x[PAIRS[j].index(a), j] = sign * 2
                x[PAIRS[j].index(b), j] = -sign * 2
                if step == 0:
                    x[PAIRS[j].index(a), j] = sign * (6 if self.bits[k] else -6)
                if step == 1 and not self.through:
                    x[PAIRS[j].index(a), j] = -sign * 6
                # Keep a nonsending double/vacancy at its listening home.
                # An arriving opposite load neutralizes it regardless of offers.
                if step == len(path) - 2 and (
                    self.mode == "two" or not self.receive[k]
                ):
                    x[PAIRS[j].index(b), j] = sign * 6
        if np.any(x[0] == x[1]):
            raise ValueError("unassigned comparator")
        return x


BOOK, DATA = HERE / "receipts.json", HERE / "late.npz"


def execute(job):
    folder, case = job
    key = case[0]
    lab = Inputs(case)
    live = []
    repair = law.Relay.repair

    def observe(writer, codes, *args, **kwargs):
        result = repair(writer, codes, *args, **kwargs)
        k = len(writer.snapshots) - 1
        if k != lab.turn:
            raise ValueError("clock")
        if k <= 5:
            lab.history.append((codes[:, -1] // 3 % 3).tolist())
            live.append([row.tobytes().hex() for row in writer.snapshots[k]])
        return result

    with patch.object(law.Relay, "repair", observe):
        first = law.settle(0, SEED, folder, source=lab.source)
    repeat = Inputs(case)
    repeat.history = lab.history
    second = law.simulate(0, SEED, late=True, source=repeat.source)
    full = packet.full_digest(first)
    if first[0] != second[0] or packet.full_digest(second) != full:
        raise ValueError("opposite order")
    law.audit(*first)
    i, t, h, seal = law.deliver(*first, 0)
    if "seed" in i:
        raise ValueError("seed")
    seals = [seal]
    for who in range(1, 20):
        other, u, g, tag = law.deliver(*first, who)
        if other != i or tag["active_sha256"] != seal["active_sha256"]:
            raise ValueError("disagreement")
        np.testing.assert_array_equal(h, g, strict=True)
        for k in t:
            np.testing.assert_array_equal(t[k], u[k], strict=True)
        seals.append(tag)
    return (
        key,
        dict(writes=len(h), full=full, seals=seals, live=live),
        dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t),
    )


def pins():
    return dict(
        previous=prior.pins(),
        seed=SEED,
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "PLAN.md"),
    )


def generate(repo):
    before = pins()
    rows, arrays = {}, {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=6) as pool:
        for key, row, values in pool.map(execute, ((folder, x) for x in cases())):
            rows[key] = row
            arrays.update({key + "_" + k: v for k, v in values.items()})
            if len(rows) % 64 == 0:
                print(len(rows), flush=True)
    if before != pins():
        raise ValueError("changed inputs")
    packet.save(BOOK, DATA, dict(**before, cases=rows), arrays)
    print(len(rows), sum(x["writes"] for x in rows.values()))


def load():
    yield from archive.deliveries(BOOK, DATA, pins(), cases())


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
