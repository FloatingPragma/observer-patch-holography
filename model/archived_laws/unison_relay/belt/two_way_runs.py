"""Two-way pulses on one preparation. One changed offer on one contact."""

from concurrent.futures import ProcessPoolExecutor
from . import runs
import json
from pathlib import Path
import sys
import numpy as np

from ...unison_reply import packet, records
from .. import law
from ..echo import clock


SEED, HERE = runs.SEED, runs.HERE
BOOK, DATA = HERE / "two_way_receipts.json", HERE / "two_way.npz"


PORT = {"A": 9, "B": 10, "S": 0, "H": None}


def cases():
    for q in runs.POL:
        for g in (5, 257):
            for mode in PORT:
                yield f"{q + 1}-{g}-{mode}", q, g, mode


class Opening(runs.Opening):
    def __init__(self, q, g, mode):
        super().__init__(66, q, 0, g, mode, False)

    def integers(self, top, *, size):
        raw = super().integers(top, size=size)
        raw[1], raw[19] = 0, 1
        return raw

    def normal(self, *, size):
        x = self.rng.normal(size=size)
        if size != (2, 30):
            return x
        self.turn += 1
        if self.turn > self.g + 3:
            return x
        for home, high in ((11, True), (1, False), (12, True), (16, True), (2, False)):
            for e in runs.base.INCIDENT[home]:
                a, b = runs.PAIRS[e]
                if home in (12, 16, 2) and (self.turn == 1 or e in (0, 9, 10)):
                    continue
                if (x[0, e] > x[1, e]) != ((a == home) == high):
                    x[:, e] = x[::-1, e].copy()
        if self.turn == 1:
            mean = x.mean(0)
            z = np.sign(x[0] - x[1]) * np.pi * np.sqrt(2)
            return np.stack((mean + z, mean - z))
        e = PORT[self.mode]
        if self.turn == self.g and e is not None:
            x[:, e] = x[::-1, e].copy()
        return x


def execute(job):
    folder, case = job
    key, q, g, mode = case

    def draw(seed):
        if seed == SEED:
            return Opening(q, g, mode)
        if seed == [SEED, 638]:
            return runs.stream(66, 0)
        raise ValueError("stream")

    a = law.settle(0, SEED, folder, source=draw)
    b = law.simulate(0, SEED, late=True, source=draw)
    full = packet.full_digest(a)
    if a[0] != b[0] or full != packet.full_digest(b):
        raise ValueError("legal replay")
    law.audit(*a)
    i, t, h, first = law.deliver(*a, 0)
    if len(h) <= g + 3 or "seed" in i:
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
        dict(full=full, writes=len(h), seals=seals),
        dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t),
    )


def pins():
    return dict(
        base=runs.pins(),
        receipts=packet.digest(runs.BOOK),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "TWO_WAY_PLAN.md"),
    )


def generate(repo):
    rows, arrays = {}, {}
    tag = pins()
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=6) as pool:
        for name, row, arm in pool.map(execute, [(folder, c) for c in cases()]):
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
