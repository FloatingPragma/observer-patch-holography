"""Two matched routes, two independently prepared origins and two terminal signs."""

from concurrent.futures import ProcessPoolExecutor
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from ...unison_reply import front, packet
from .. import law
from ..belt import runs as belt
from . import runs

HERE = runs.HERE
BOOK, DATA = HERE / "detour_receipts.json", HERE / "detour.npz"
SEED, DEPTH = runs.SEED, runs.DEPTH
T = 9
SETTINGS = ((11, 0), (11, 1), (11, 2), (11, 3), (1, 1), (1, 2), (1, 3))
GROUPS = tuple(
    (route, q, home, j) for route, q, (home, j) in product((0, 1), belt.POL, SETTINGS)
)


def series(route, q, home, j):
    for k in range(1, DEPTH + 1):
        yield f"{route}-{q + 1}-{home}-{j}-{k}", route, q, home, j, k


def cases():
    for group in GROUPS:
        yield from series(*group)


class Opening(runs.Opening):
    def __init__(self, route, q):
        super().__init__(T, q, 164)
        self.route = route

    def normal(self, *, size):
        x = super().normal(size=size)
        if self.route and size == (2, 30) and self.turn in (2, 3):
            for e in belt.base.INCIDENT[16]:
                target = 11 if e == 10 and self.turn == 3 else 16
                if (x[0, e] > x[1, e]) != (belt.PAIRS[e][0] == target):
                    x[:, e] = x[::-1, e].copy()
        return x


class Detector(runs.Detector):
    def random(self, count):
        x = super().random(count)
        if self.k == T:
            x[:] = self.target
        return x


def validate(i, t, h, route, q):
    if len(h) != T or "seed" in i or np.flatnonzero(h[-1]).tolist() != [5, 15]:
        raise ValueError("receiver")
    w = front._words(i)
    f = front._gains(front.field.layout(i), w, t["lab"])
    target = np.zeros((T, 30))
    target[0] = q * belt.W
    if route:
        target[1:3, 10] = [-1, 1]
    target[6, [5, 14]] = [1, 1]
    target[7, 19] = -1
    target[8, 21] = 1
    np.testing.assert_array_equal(f, target)
    np.testing.assert_array_equal(w[-1, :, -1] // 3 % 3, 1)
    np.testing.assert_allclose(
        abs(t["lo"] - t["hi"]), 2 * np.pi * np.sqrt(12), rtol=0, atol=1e-10
    )


def execute(folder, case, u):
    name, route, q, origin, j, _ = case

    def draw(seed):
        if seed == SEED:
            return Opening(route, q)
        if seed == [SEED, 638]:
            detector = Detector(T, None, 164)
            detector.target = u
            return detector
        raise ValueError("stream")

    phase = (origin, j * np.pi / 2)
    a = law.settle(0, SEED, folder, source=draw, phase=phase)
    b = law.simulate(0, SEED, late=True, source=draw, phase=phase)
    full = packet.full_digest(a)
    if a[0] != b[0] or full != packet.full_digest(b):
        raise ValueError("legal order")
    law.audit(*a)
    i, t, h, seal = law.deliver(*a, 0)
    validate(i, t, h, route, q)
    seals = [seal]
    for peer in range(1, 20):
        other, x, y, s = law.deliver(*a, peer)
        if other != i or seal["active_sha256"] != s["active_sha256"]:
            raise ValueError("delivery")
        np.testing.assert_array_equal(y, h, strict=True)
        for k in t:
            np.testing.assert_array_equal(x[k], t[k], strict=True)
        seals.append(s)
    return (
        name,
        dict(full=full, writes=T, seals=seals, uniform=u),
        dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t),
    )


def batch(job):
    folder, group = job
    lo, hi = np.zeros(2), np.ones(2)
    out = []
    for case in series(*group):
        u = (lo + hi) / 2
        row = execute(folder, case, u.tolist())
        out.append(row)
        hit = row[2]["hand"][-1, [5, 15]] > 0
        lo[hit] = u[hit]
        hi[~hit] = u[~hit]
    return out


def pins():
    return dict(
        previous=runs.pins(),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "DETOUR_PLAN.md"),
    )


def generate(repo):
    tag = pins()
    rows, arrays = {}, {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=6) as pool:
        for group in pool.map(batch, [(folder, g) for g in GROUPS]):
            for name, row, arm in group:
                rows[name] = row
                arrays.update({name + "_" + k: v for k, v in arm.items()})
    if tag != pins():
        raise ValueError("inputs changed")
    packet.save(BOOK, DATA, dict(**tag, cases=rows), arrays)
    print(len(rows), sum(r["writes"] for r in rows.values()), "writes")


def load():
    yield from runs.deliveries(BOOK, DATA, pins(), cases())


def brackets():
    rows = json.loads(BOOK.read_bytes())["cases"]
    results = {}
    for (name, route, q, home, j, k), (key, (i, t, h)) in zip(
        cases(), load(), strict=True
    ):
        validate(i, t, h, route, q)
        if k == 1:
            lo, hi = np.zeros(2), np.ones(2)
        u = (lo + hi) / 2
        if key != name or rows[key]["uniform"] != u.tolist():
            raise ValueError("unexpected detector draws")
        hit = h[-1, [5, 15]] > 0
        lo[hit] = u[hit]
        hi[~hit] = u[~hit]
        if k == DEPTH:
            for r, source in enumerate((11, 1)):
                index = (route, q, source, j if source == home else 0)
                current = (float(lo[r]), float(hi[r]))
                if index in results and results[index] != current:
                    raise ValueError("spectator changed")
                results[index] = current
    return results


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
