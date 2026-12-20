"""Prescribed source pair, released probes. Every arm executes full Relay."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

from ...unison_reply import packet, records
from .. import law

HERE = Path(__file__).parent
BOOK = HERE / "receipts.json"
DATA = HERE / "deliveries.npz"
SEED = 202612206
RANK = [12, 19, 18, 11, 0, 14, 1, 10, 2, 13, 17, 3, 4, 16, 5, 6, 7, 8, 9, 15]
N = 256
SITES = [4, 14]
NEIGHBORS = [[3, 7, 0], [10, 13, 19]]
EDGES = [[3, 29, 4], [17, 16, 28]]
OUT = [[-1, 1, -1], [-1, -1, 1]]


def cases():
    for panel in (0, 1):
        for n in range(16 if not panel else N):
            q = 1 - 2 * (n % 2)
            for s in (-1, 0, 1):
                yield f"{panel}-{n}-{s + 1}", panel, n, q, s


class Opening:
    def __init__(self, panel, n, q, s):
        self.rng = np.random.default_rng([SEED, panel, n, 1])
        self.panel, self.n, self.q, self.s = panel, n, q, s
        self.turn = 0

    def integers(self, top, *, size):
        if (top, size) != (7, 20):
            raise ValueError("opening size")
        loads = np.ones(20, int)
        loads[[1, 2, 4, 14]] += [-self.s, self.s, self.q, -self.q]
        return np.array([0, 1, 6])[loads]

    def permutation(self, n):
        if n != 20:
            raise ValueError("ballot size")
        return np.array(RANK)

    def normal(self, *, size):
        x = self.rng.normal(size=size)
        if size == (2, 30):
            self.turn += 1
            if self.turn <= 2:
                # Sort the input pairs so the two probes stay put.
                for edges, signs, q in zip(EDGES, OUT, (self.q, -self.q), strict=True):
                    for e, r in zip(edges, signs, strict=True):
                        if (x[0, e] > x[1, e]) != (q * r > 0):
                            x[:, e] = x[::-1, e].copy()
                if self.turn == 1:
                    mean = x.mean(0)
                    z = np.sign(x[0] - x[1]) * np.pi * np.sqrt(2)
                    return np.stack((mean + z, mean - z))
            if self.turn == 3 and self.panel == 0:
                for e, r, bit in zip(
                    EDGES[0], OUT[0], format(self.n // 2, "03b"), strict=True
                ):
                    if (x[0, e] > x[1, e]) != (bit == "1"):
                        x[:, e] = x[::-1, e].copy()
        elif size == 30:
            if self.turn == 2 and self.panel == 0:
                x[EDGES[0]] = np.array([-0.03, 0.03, 0]) * OUT[0] / np.sqrt(3)
        elif size != (12, 4):
            raise ValueError("unexpected apparatus")
        return x


def source(panel, n, q, s):
    def draw(seed):
        if seed == SEED:
            return Opening(panel, n, q, s)
        if seed == [SEED, 638]:
            return np.random.default_rng([SEED, panel, n, 0])
        raise ValueError("unknown input")

    return draw


def execute(job):
    base, (name, *settings) = job
    draw = source(*settings)
    a = law.settle(0, SEED, base, source=draw)
    b = law.simulate(0, SEED, late=True, source=draw)
    full = packet.full_digest(a)
    if a[0] != b[0] or full != packet.full_digest(b):
        raise ValueError("different legal orders")
    law.audit(*a)
    i, t, h, first = law.deliver(*a, 0)
    seals = [first]
    for home in range(1, 20):
        info, tape, hands, seal = law.deliver(*a, home)
        if (
            i != info
            or "seed" in info
            or first["active_sha256"] != seal["active_sha256"]
        ):
            raise ValueError("different active records")
        np.testing.assert_array_equal(hands, h, strict=True)
        for k, v in t.items():
            np.testing.assert_array_equal(tape[k], v, strict=True)
        seals.append(seal)
    row = dict(full=full, writes=len(h), seals=seals)
    return name, row, dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t)


def pins():
    return dict(
        seed=SEED,
        collider=packet.pin(),
        files={
            k: packet.digest(HERE / k)
            for k in (
                "PLAN.md",
                "acquire.py",
                "../law.py",
                "../../unison_reply/law.py",
                "../../unison_spindle/law.py",
                "../../unison_spindle/repair.mjs",
                "../../unison_loom/connection.py",
                "../../unison/versions.py",
                "../../unison_thread/law.py",
            )
        },
    )


def generate(repo):
    rows, arrays = {}, {}
    with packet.collider(repo) as base, ProcessPoolExecutor(max_workers=5) as pool:
        for key, row, data in pool.map(execute, [(base, c) for c in cases()]):
            rows[key] = row
            arrays.update({key + "_" + name: x for name, x in data.items()})
            if len(rows) % 60 == 0 or len(rows) == 48:
                print(len(rows), flush=True)
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    rows = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or list(rows) != [
        c[0] for c in cases()
    ]:
        raise ValueError("different receipts")
    with np.load(DATA, allow_pickle=False) as f:
        for key, row in rows.items():
            i, t, h = packet.unpack(f, key)
            seals = row["seals"]
            if (
                row["writes"] != len(h)
                or [s["receiver"] for s in seals] != list(range(20))
                or any(
                    s["active_sha256"] != seals[0]["active_sha256"]
                    or s["last_repair"] != len(h)
                    or s["last_receipt"] + 1 != s["seal"]
                    for s in seals
                )
            ):
                raise ValueError("bad seals")
            records.verify(i, t, h)
            yield key, (i, t, h)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
