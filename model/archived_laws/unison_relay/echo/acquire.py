"""One unilateral pulse, input controls and two panels of withheld settings."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

from ...unison_reply import packet, records
from .. import fresh, law

HERE = Path(__file__).parent
DATA = HERE / "echo.npz"
BOOK = HERE / "receipts.json"
EDGES = [17, 8, 28, 16]
N = 64


def settings():
    return np.random.default_rng(202612203).integers(2, size=N).tolist()


def cases():
    for name in ("native", "fivePlus", "fiveMinus", "fourteenPlus"):
        for pulse in (0, 1, 3):
            yield f"{name}-{pulse}", pulse, name, 0
    for pulse in (0, 1):
        for pattern in range(16):
            yield f"order-{pulse}-{pattern}", pulse, "order", pattern
    for mode in ("fixed", "fresh"):
        for n, pulse in enumerate(settings()):
            yield f"{mode}-{n}", pulse, mode, n


class Source(fresh.Inputs):
    def __init__(self, stream, pulse, mode, n):
        super().__init__(1000 + n if mode == "fresh" else 2, stream)
        self.pulse, self.mode, self.trial = pulse, mode, n

    def normal(self, *, size):
        x = super().normal(size=size)
        if size == (2, 30):
            if self.n == 3:
                x[0, 16] += np.sqrt(2) * (2 * np.pi / 3) * self.pulse
            if self.n == 4 and self.mode == "order":
                for e, b in zip(EDGES, format(self.trial, "04b"), strict=True):
                    if (x[0, e] > x[1, e]) != (b == "1"):
                        x[:, e] = x[::-1, e].copy()
        return x

    def random(self, size):
        x = super().random(size)
        if self.n == 3:
            if self.mode == "fivePlus":
                x[1] = 0.01
            elif self.mode == "fiveMinus":
                x[1] = 0.99
            elif self.mode == "fourteenPlus":
                x[4] = 0.01
            elif self.mode in ("fixed", "fresh"):
                x[1] = np.random.default_rng([202612204, self.trial]).random()
        return x


def source(pulse, mode, n):
    def draw(seed):
        if seed == fresh.SEED:
            return Source(1, pulse, mode, n)
        if seed == [fresh.SEED, 638]:
            return Source(0, pulse, mode, n)
        raise ValueError("unexpected input stream")

    return draw


def execute(job):
    base, (key, pulse, mode, n) = job
    draw = source(pulse, mode, n)
    a = law.settle(0, fresh.SEED, base, source=draw)
    b = law.simulate(0, fresh.SEED, late=True, source=draw)
    full = packet.full_digest(a)
    if a[0] != b[0] or full != packet.full_digest(b):
        raise ValueError("order changed settlement")
    law.audit(*a)
    i, t, h, first = law.deliver(*a, 0)
    seals = [first]
    for site in range(1, 20):
        info, tape, hands, last = law.deliver(*a, site)
        if (
            i != info
            or "seed" in info
            or first["active_sha256"] != last["active_sha256"]
        ):
            raise ValueError("disagreement")
        np.testing.assert_array_equal(h, hands, strict=True)
        for name, v in t.items():
            np.testing.assert_array_equal(v, tape[name], strict=True)
        seals.append(last)
    row = dict(full=full, writes=len(h), seals=seals)
    return key, row, dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t)


def pins():
    return dict(
        parent=packet.digest(fresh.BOOK),
        seed=fresh.SEED,
        collider=packet.pin(),
        files={
            k: packet.digest(HERE / k)
            for k in (
                "acquire.py",
                "PLAN.md",
                "../law.py",
                "../fresh.py",
                "../../unison_reply/law.py",
                "../../unison_spindle/law.py",
                "../../unison_spindle/repair.mjs",
                "../../unison_loom/connection.py",
                "../../unison/versions.py",
            )
        },
    )


def generate(repo):
    rows, arrays = {}, {}
    with packet.collider(repo) as base, ProcessPoolExecutor(max_workers=4) as pool:
        for key, row, data in pool.map(execute, [(base, c) for c in cases()]):
            rows[key] = row
            arrays.update({key + "_" + name: x for name, x in data.items()})
            if len(rows) % 20 == 0:
                print(len(rows), flush=True)
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    book = json.loads(BOOK.read_bytes())
    rows = book.pop("cases")
    if book != dict(**pins(), file=packet.digest(DATA)) or list(rows) != [
        c[0] for c in cases()
    ]:
        raise ValueError("archive mismatch")
    with np.load(DATA, allow_pickle=False) as f:
        for key, row in rows.items():
            i, t, h = packet.unpack(f, key)
            seals = row["seals"]
            if (
                row["writes"] != len(h)
                or [s["receiver"] for s in seals] != list(range(20))
                or len({s["active_sha256"] for s in seals}) != 1
                or any(
                    s["last_repair"] != len(h) or s["last_receipt"] + 1 != s["seal"]
                    for s in seals
                )
            ):
                raise ValueError("missing delivery")
            records.verify(i, t, h)
            yield key, (i, t, h)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
