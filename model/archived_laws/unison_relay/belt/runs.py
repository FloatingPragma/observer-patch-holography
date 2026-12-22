"""Six-edge insertions with common offers. Only the draws and the calibration phase change."""

from concurrent.futures import ProcessPoolExecutor
from itertools import product
import json
from pathlib import Path
import sys
import numpy as np

from ...unison_reply import packet, records
from .. import law
from ..echo import clock
from ..radar import runs as base

SEED = 202612420
HERE = Path(__file__).parent
BOOK, DATA = HERE / "receipts.json", HERE / "belt.npz"
END = base.END
SIDE = (6, 7, 10, 11, 12, 15, 16, 17)
RANK = [11, 4, 19, 1, 10, 17, 14, 15, 18, 0, 13, 6, 16, 9, 12, 8, 7, 5, 2, 3]
PAIRS = base.PAIRS
W = np.array([int(a in SIDE) - int(b in SIDE) for a, b in PAIRS])
CUT = np.flatnonzero(W)
POL = (-1, 0, 1)
DEPTH = 16


def groups():
    for g, s, mode, q in product((5, 6, 33), (-1, 1), ("both", "A", "B"), POL):
        yield [(f"cal-{g}-{s + 1}-{mode}-{q + 1}", 0, q, s, g, mode, False, 0, 0)]
    for g, s, q in product((5, 6), (-1, 1), (-1, 1)):
        yield [(f"flip-{g}-{s + 1}-{q + 1}", 0, q, s, g, "both", True, 0, 0)]
    for n, q in product(range(1, 65), POL):
        yield [
            (
                f"{n}-{q + 1}",
                n,
                q,
                (-1) ** n,
                5 + ((n - 1) // 2) % 2,
                "both",
                False,
                0,
                0,
            )
        ]
    for g, q, j in [(*x, 0) for x in product((5, 6), POL)] + [(5, 0, 1)]:
        yield [
            (f"time-{g}-{q + 1}-{j}-{k}", -1, q, -1, g, "both", False, j, k)
            for k in range(1, DEPTH + 1)
        ]


def cases():
    for group in groups():
        yield from group


def stream(n, bit):
    return np.random.default_rng([SEED, 65 if n == -1 else n, bit])


class Opening(base.Opening):
    def __init__(self, n, q, s, g, mode, flip):
        super().__init__(0, 11, g, s, mode)
        self.n, self.q, self.flip = n, q, flip
        self.rng = stream(n, 1)

    def integers(self, top, *, size):
        raw = super().integers(top, size=size)
        w = self.q * W
        if self.flip:
            w[25] *= -1
        for e in CUT:
            a, b = PAIRS[e]
            if raw[a] != 1 or raw[b] != 1:
                raise ValueError("nonmatching cut")
            raw[a] = [0, 1, 6][1 - w[e]]
            raw[b] = [0, 1, 6][1 + w[e]]
        return raw

    def permutation(self, n):
        if n != 20:
            raise ValueError("ballot")
        return np.array(RANK)

    def normal(self, *, size):
        x = super().normal(size=size)
        if self.n == -1 and size == (2, 30) and 1 < self.turn <= self.g:
            mean = x.mean(0)
            z = np.sign(x[0] - x[1]) * np.pi * np.sqrt(2)
            return np.stack((mean + z, mean - z))
        return x


class Detector:
    def __init__(self, n, q, g, u):
        self.rng = stream(n, 0)
        self.q, self.g, self.u = q, g, u
        self.k = 0

    def random(self, count):
        self.k += 1
        if self.k == 1:
            ids = sorted(
                [1, 2] + ([v for e in CUT for v in PAIRS[e]] if self.q else [])
            )
            if count != len(ids):
                raise ValueError(("initial mask", count, len(ids)))
            return self.rng.random(20)[ids]
        x = self.rng.random(count)
        if self.k <= END and count != int(self.k == self.g):
            raise ValueError(("unexpected hold read", self.k, count))
        if self.k == self.g and self.u is not None:
            x[0] = self.u
        return x


def execute(folder, case, u):
    key, n, q, s, g, mode, flip, j, _ = case

    def draw(seed):
        if seed == SEED:
            return Opening(n, q, s, g, mode, flip)
        if seed == [SEED, 638]:
            return Detector(n, q, g, u)
        raise ValueError("stream")

    phase = (16, np.pi / 2) if j else None
    a = law.settle(0, SEED, folder, source=draw, phase=phase)
    b = law.simulate(0, SEED, late=True, source=draw, phase=phase)
    full = packet.full_digest(a)
    if a[0] != b[0] or full != packet.full_digest(b):
        raise ValueError("legal replay")
    law.audit(*a)
    i, t, h, first = law.deliver(*a, 0)
    if len(h) <= END or h[g - 1, 11] == 0 or "seed" in i:
        raise ValueError("invalid release")
    seals = [first]
    for who in range(1, 20):
        info, tape, hand, seal = law.deliver(*a, who)
        if info != i or seal["active_sha256"] != first["active_sha256"]:
            raise ValueError("record mismatch")
        for name in t:
            np.testing.assert_array_equal(t[name], tape[name], strict=True)
        np.testing.assert_array_equal(h, hand, strict=True)
        seals.append(seal)
    return (
        key,
        dict(full=full, writes=len(h), seals=seals, uniform=u),
        dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t),
    )


def batch(job):
    folder, group = job
    low, high = 0.0, 1.0
    out = []
    for case in group:
        u = (low + high) / 2 if case[-1] else None
        record = execute(folder, case, u)
        if u is not None:
            if record[2]["hand"][case[4] - 1, 11] > 0:
                low = u
            else:
                high = u
        out.append(record)
    return out


def pins():
    return dict(
        previous=base.pins(),
        seed=SEED,
        files={k: packet.digest(HERE / k) for k in ("runs.py", "PLAN.md")},
    )


def generate(repo):
    rows, arrays = {}, {}
    tag = pins()
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=6) as pool:
        for group in pool.map(batch, [(folder, g) for g in groups()]):
            for name, row, arm in group:
                rows[name] = row
                arrays.update({name + "_" + k: v for k, v in arm.items()})
            if len(rows) % 50 == 0:
                print(len(rows), flush=True)
    if pins() != tag:
        raise ValueError("changed")
    packet.save(BOOK, DATA, dict(**tag, cases=rows), arrays)
    print(len(rows), sum(r["writes"] for r in rows.values()), "writes")


def load():
    meta = json.loads(BOOK.read_bytes())
    rows = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or list(rows) != [
        c[0] for c in cases()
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
