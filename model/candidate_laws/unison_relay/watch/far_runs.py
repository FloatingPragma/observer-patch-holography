"""A six-transfer excursion through home 8. No changes to Relay."""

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
BOOK, DATA = HERE / "far_receipts.json", HERE / "far.npz"
DEPTH, SEED = runs.DEPTH, runs.SEED
Detector = runs.Detector
GROUPS = tuple(product((10, 12), (0, 1), belt.POL, (0, 2)))
JOURNEY = (11, 12, 17, 8, 17, 12, 11)


def series(T, route, q, j):
    for k in range(1, DEPTH + 1):
        yield f"{T}-{route}-{q + 1}-{j}-{k}", T, route, q, j, k


def cases():
    for group in GROUPS:
        yield from series(*group)


class Opening(runs.Opening):
    def __init__(self, T, route, q, n):
        super().__init__(T, q, n)
        self.route = route

    def normal(self, *, size):
        x = super().normal(size=size)
        if not self.route or size != (2, 30) or not 2 <= self.turn <= 7:
            return x
        a, b = JOURNEY[self.turn - 2 : self.turn]
        for home in (a, b):
            for e in belt.base.INCIDENT[home]:
                sides = belt.PAIRS[e]
                target = b if a in sides and b in sides else home
                if (x[0, e] > x[1, e]) != (sides[0] == target):
                    x[:, e] = x[::-1, e].copy()
        return x


def validate(i, t, h, T, route, q):
    if len(h) != T or "seed" in i or np.flatnonzero(h[-1]).tolist() != [5, 15]:
        raise ValueError("meeting")
    w = front._words(i)
    f = front._gains(front.field.layout(i), w, t["lab"])
    want = np.zeros((T, 30))
    want[0] = q * belt.W
    if route:
        want[1, 9], want[2, 11], want[3, 25] = -1, -1, 1
        want[4, 25], want[5, 11], want[6, 9] = -1, 1, 1
    want[T - 3, [5, 14]] = [1, 1]
    want[T - 2, 19] = -1
    want[T - 1, 21] = 1
    np.testing.assert_array_equal(f, want)
    np.testing.assert_array_equal(w[-1, :, -1] // 3 % 3, 1)
    np.testing.assert_allclose(
        abs(t["lo"] - t["hi"]), 2 * np.pi * np.sqrt(12), rtol=0, atol=1e-10
    )


def execute(folder, case, u, n=165):
    name, T, route, q, j, _ = case

    def draw(seed):
        if seed == SEED:
            return Opening(T, route, q, n)
        if seed == [SEED, 638]:
            return Detector(T, u, n)
        raise ValueError("stream")

    phase = (11, j * np.pi / 2)
    a = law.settle(0, SEED, folder, source=draw, phase=phase)
    b = law.simulate(0, SEED, late=True, source=draw, phase=phase)
    full = packet.full_digest(a)
    if a[0] != b[0] or full != packet.full_digest(b):
        raise ValueError("legal order")
    law.audit(*a)
    i, t, h, seal = law.deliver(*a, 0)
    validate(i, t, h, T, route, q)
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
    lo, hi = 0.0, 1.0
    out = []
    for case in series(*group):
        u = (lo + hi) / 2
        row = execute(folder, case, u)
        out.append(row)
        if row[2]["hand"][-1, 5] > 0:
            lo = u
        else:
            hi = u
    return out


def pins():
    return dict(
        previous=runs.pins(),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "FAR_PLAN.md"),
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
    meta = json.loads(BOOK.read_bytes())["cases"]
    result = {}
    for (name, T, route, q, j, k), (key, (i, t, h)) in zip(
        cases(), load(), strict=True
    ):
        validate(i, t, h, T, route, q)
        if k == 1:
            lo, hi = 0.0, 1.0
        u = (lo + hi) / 2
        if key != name or meta[name]["uniform"] != u:
            raise ValueError("bisection")
        if h[-1, 5] > 0:
            lo = u
        else:
            hi = u
        if k == DEPTH:
            result[T, route, q, j] = (lo, hi)
    return result


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
