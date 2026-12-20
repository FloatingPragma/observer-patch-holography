"""Transport both unreset hands to one terminal comparison on a full L0 sphere."""

from concurrent.futures import ProcessPoolExecutor
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from ...unison_reply import front, packet, records
from .. import law
from ..belt import runs as belt
from ..echo import clock

HERE = Path(__file__).parent
BOOK, DATA = HERE / "receipts.json", HERE / "watch.npz"
DEPTH = 12
SEED = belt.SEED
GROUPS = tuple(product((5, 6, 7), belt.POL, range(4)))


def series(T, q, j):
    for k in range(1, DEPTH + 1):
        yield f"{T}-{q + 1}-{j}-{k}", T, q, j, k


def cases():
    for group in GROUPS:
        yield from series(*group)


class Opening(belt.Opening):
    def __init__(self, T, q, n=163):
        super().__init__(n, q, 0, T, "both", False)

    def integers(self, top, *, size):
        raw = super().integers(top, size=size)
        raw[1], raw[19] = 0, 1
        return raw

    def normal(self, *, size):
        x = self.rng.normal(size=size)
        if size == 30:
            # The last two rankings are experimental settings. The instrument
            # adds the realized electric contribution to these closing errors.
            if self.turn == self.g - 2:
                x[19], x[21] = -4.0, 0.0
            if self.turn == self.g - 1:
                x[21] = -6.0
            return x
        if size != (2, 30):
            return x
        self.turn += 1
        t, T = self.turn, self.g
        if t > T:
            raise ValueError("meeting missed")
        if t < T:
            for home, high in (
                (1, False),
                (11, True),
                (5, False),
                (10, True),
                (15, True),
            ):
                if home in (5, 10) and t < T - 2 or home == 15 and t < T - 1:
                    continue
                if home in (1, 11) and t > T - 2:
                    continue
                for e in belt.base.INCIDENT[home]:
                    if (t == T - 2 and e in (5, 14)) or (t == T - 1 and e == 19):
                        high_end = {5: 1, 14: 10, 19: 15}[e]
                    elif t == T - 1 and e == 21:
                        # Must see vacancy with single before 15 receives the double.
                        high_end = 15
                    else:
                        a, b = belt.PAIRS[e]
                        high_end = home if high else a + b - home
                    if (x[0, e] > x[1, e]) != (belt.PAIRS[e][0] == high_end):
                        x[:, e] = x[::-1, e].copy()
        mean = x.mean(0)
        z = np.sign(x[0] - x[1]) * np.pi * np.sqrt(2)
        return np.stack((mean + z, mean - z))


class Detector:
    def __init__(self, T, u, n=163):
        self.rng = belt.stream(n, 0)
        self.T, self.u, self.k = T, u, 0

    def random(self, count):
        self.k += 1
        x = self.rng.random(count)
        if self.k == self.T:
            if count != 2:
                raise ValueError("unexpected terminal mask")
            if self.u is not None:
                x[0] = self.u
        return x


def validate(i, t, h, T, q):
    if len(h) != T or "seed" in i or np.flatnonzero(h[-1]).tolist() != [5, 15]:
        raise ValueError("meeting")
    w = front._words(i)
    f = front._gains(front.field.layout(i), w, t["lab"])
    want = np.zeros((T, 30))
    want[0] = q * belt.W
    want[T - 3, [5, 14]] = [1, 1]
    want[T - 2, 19] = -1
    want[T - 1, 21] = 1
    np.testing.assert_array_equal(f, want)
    np.testing.assert_array_equal(w[-1, :, -1] // 3 % 3, 1)
    np.testing.assert_allclose(
        abs(t["lo"] - t["hi"]), 2 * np.pi * np.sqrt(12), rtol=0, atol=1e-10
    )
    if h[:-1, 1].any() or h[:-1, 11].any():
        # At the departure, the old homes become single. Their signals are
        # from other hands. The moving pair is unmeasured until the collision.
        for a, steps in ((1, [T - 3]), (11, [T - 3])):
            np.testing.assert_array_equal(np.flatnonzero(h[:, a]), steps)


def execute(folder, case, u, n=163):
    name, T, q, j, _ = case

    def draw(seed):
        if seed == SEED:
            return Opening(T, q, n)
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
    validate(i, t, h, T, q)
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
        previous=belt.pins(),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "PLAN.md"),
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


def deliveries(book, data, tag, inventory):
    meta = json.loads(book.read_bytes())
    rows = meta.pop("cases")
    if meta != dict(**tag, file=packet.digest(data)) or list(rows) != [
        case[0] for case in inventory
    ]:
        raise ValueError("receipt")
    with np.load(data, allow_pickle=False) as f:
        for key, row in rows.items():
            i, t, h = packet.unpack(f, key)
            sig = clock.commitment(i, t, h)
            if (
                row["writes"] != len(h)
                or len(row["seals"]) != 20
                or any(
                    s["receiver"] != r
                    or s["active_sha256"] != sig
                    or s["last_repair"] != len(h)
                    or s["last_receipt"] + 1 != s["seal"]
                    for r, s in enumerate(row["seals"])
                )
            ):
                raise ValueError("seal")
            records.verify(i, t, h)
            yield key, (i, t, h)


def load():
    yield from deliveries(BOOK, DATA, pins(), cases())


def brackets():
    meta = json.loads(BOOK.read_bytes())["cases"]
    result = {}
    for (name, T, q, j, k), (key, (i, t, h)) in zip(cases(), load(), strict=True):
        validate(i, t, h, T, q)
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
            result[T, q, j] = (lo, hi)
    return result


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
