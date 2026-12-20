"""One hand and one detector for three calibrated trips."""

from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
import json
import sys
import numpy as np

from ...unison_reply import front, packet
from .. import law
from ..watch import round_runs as prior, runs

HERE = Path(__file__).parent
BOOK, DATA = HERE / "clock_receipts.json", HERE / "clock.npz"
DEPTH = 22
SEED = prior.SEED
GROUPS = tuple(product(("wait", "near", "far"), (0, 2)))


def series(route, j):
    for k in range(1, DEPTH + 1):
        yield f"{route}-{j}-{k}", route, j, k


def cases():
    for group in GROUPS:
        yield from series(*group)


def journey(route, k):
    if k in (2, 3):
        if route == "far":
            return prior.OUT if k == 2 else prior.BACK
        if route == "near":
            return (1, 0) if k == 2 else (0, 1)
    if k == 8:
        return (1, 2)
    if k == 9:
        return (2, 9)
    return (1,)


class Opening(prior.Inputs):
    def __init__(self, route):
        super().__init__(0, 0)
        self.route = route

    def normal(self, *, size):
        x = self.rng.normal(size=size)
        if size == 30:
            if self.turn in (1, 2):
                if self.turn == 1:
                    x[1] = 12.0
                else:
                    x[9] = 12.0
                    x[1] = -12.0
            if self.turn in (7, 8):
                x[6] = -24.0
            return x
        if size != (2, 30):
            return x
        self.turn += 1
        path = journey(self.route, self.turn)
        wanted = {tuple(sorted((a, b))): a for a, b in zip(path, path[1:])}
        for e, (a, b) in enumerate(prior.PAIRS):
            if (a, b) in wanted:
                high = wanted[a, b]
            elif 9 in (a, b):
                high = 9
            elif a in path or b in path:
                high = b if a in path else a
            else:
                continue
            if (x[0, e] > x[1, e]) != (a == high):
                x[:, e] = x[::-1, e].copy()
        z = np.sign(x[0] - x[1]) * np.pi * np.sqrt(2)
        return np.stack((x.mean(0) + z, x.mean(0) - z))


class Detector:
    def __init__(self, u):
        self.rng = np.random.default_rng([SEED, 638])
        self.u = u
        self.k = 0

    def random(self, count):
        self.k += 1
        x = self.rng.random(count)
        if self.k == 9:
            if count != 2:
                raise ValueError("terminal count")
            x[1] = self.u
        return x


def validate(i, t, h, route):
    if len(h) != 9 or "seed" in i or np.flatnonzero(h[-1]).tolist() != [2, 9]:
        raise ValueError("meeting")
    w = front._words(i)
    f = front._gains(front.field.layout(i), w, t["lab"])
    want = np.zeros_like(f)
    for k in range(1, 10):
        path = journey(route, k)
        for a, b in zip(path, path[1:]):
            want[k - 1, prior.PAIRS.index(tuple(sorted((a, b))))] = 1 if a < b else -1
    np.testing.assert_array_equal(f, want)
    np.testing.assert_allclose(
        abs(t["lo"] - t["hi"]), 2 * np.pi * np.sqrt(12), rtol=0, atol=1e-10
    )


def execute(folder, case, u):
    name, route, j, _ = case

    def draw(seed):
        if seed == SEED:
            return Opening(route)
        if seed == [SEED, 638]:
            return Detector(u)
        raise ValueError("stream")

    phase = (1, j * np.pi / 2)
    a = law.settle(0, SEED, folder, source=draw, phase=phase)
    b = law.simulate(0, SEED, late=True, source=draw, phase=phase)
    full = packet.full_digest(a)
    if a[0] != b[0] or full != packet.full_digest(b):
        raise ValueError("legal order")
    law.audit(*a)
    i, t, h, seal = law.deliver(*a, 0)
    validate(i, t, h, route)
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
        dict(full=full, writes=9, seals=seals, uniform=u),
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
        if row[2]["hand"][-1, 9] > 0:
            lo = u
        else:
            hi = u
    return out


def pins():
    return dict(
        previous=prior.pins(),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "CLOCK_PLAN.md"),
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
    for (name, route, j, k), (key, (i, t, h)) in zip(cases(), load(), strict=True):
        validate(i, t, h, route)
        if k == 1:
            lo, hi = 0.0, 1.0
        u = (lo + hi) / 2
        if key != name or meta[name]["uniform"] != u:
            raise ValueError("bisection")
        if h[-1, 9] > 0:
            lo = u
        else:
            hi = u
        if k == DEPTH:
            result[route, j] = (lo, hi)
    return result


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
