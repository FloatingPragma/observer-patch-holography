"""Full Relay settlements for a source that changes the angular transport."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
import numpy as np
from ....unison_reply import packet
from ... import law
from ...watch import runs as archive
from .. import runs as belt

HERE = Path(__file__).parent
BOOK = HERE / "receipts.json"
DATA = HERE / "deliveries.npz"


def settings():
    for g in (5, 9, 10):
        for q in (0,) if g == 10 else belt.POL:
            for reverse in (True, False) if g == 9 and q else (True,):
                for phase in (0, 2):
                    yield (g, q, reverse, phase)


def cases(setting):
    g, q, rev, j = setting
    for k in range(1, 1 + (14 if g == 9 else 6)):
        yield f"{g}-{q + 1}-{int(rev)}-{j}-{k}", g, q, rev, j, k


def inventory():
    for s in settings():
        yield from cases(s)


class Opening(belt.Opening):
    def __init__(self, g, q, reverse):
        super().__init__(-1, q, -1, g, "B", False)
        self.reverse = reverse

    def integers(self, top, *, size):
        raw = super().integers(top, size=size)
        if self.reverse:
            raw[[12, 13]] = raw[[13, 12]]
        return raw


def execute(folder, case, u):
    key, g, q, reverse, j, k = case

    def draw(seed):
        if seed == belt.SEED:
            return Opening(g, q, reverse)
        if seed == [belt.SEED, 638]:
            return belt.Detector(-1, q, g, u)
        raise ValueError("stream")

    opts = dict(source=draw, phase=(16, j * np.pi / 2))
    raw = law.settle(0, belt.SEED, folder, **opts)
    opposite = law.simulate(0, belt.SEED, late=True, **opts)
    full = packet.full_digest(raw)
    if raw[0] != opposite[0] or full != packet.full_digest(opposite):
        raise ValueError("service disagreement")
    law.audit(*raw)
    i, t, h, seal = law.deliver(*raw, 0)
    if "seed" in i:
        raise ValueError("seed leak")
    seals = [seal]
    for who in range(1, 20):
        other, tape, hand, tag = law.deliver(*raw, who)
        if other != i or tag["active_sha256"] != seal["active_sha256"]:
            raise ValueError("disagreement")
        np.testing.assert_array_equal(hand, h, strict=True)
        for name in t:
            np.testing.assert_array_equal(t[name], tape[name], strict=True)
        seals.append(tag)
    return (
        key,
        dict(full=full, writes=len(h), uniform=u, seals=seals),
        dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t),
    )


def batch(job):
    folder, setting = job
    g = setting[0]
    lo, hi = 0.0, 1.0
    result = []
    for case in cases(setting):
        u = (lo + hi) / 2
        key, row, arm = execute(folder, case, u)
        result.append((key, row, arm))
        if len(arm["hand"]) < g or arm["hand"][g - 1, 11] == 0:
            break
        if arm["hand"][g - 1, 11] > 0:
            lo = u
        else:
            hi = u
    return result


def pins():
    return dict(
        previous=belt.pins(),
        plan=packet.digest(HERE / "PLAN.md"),
        driver=packet.digest(Path(__file__)),
    )


def generate(repo):
    meta = pins()
    rows, arrays = {}, {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=4) as pool:
        for group in pool.map(batch, [(folder, s) for s in settings()]):
            for key, row, tape in group:
                rows[key] = row
                arrays.update({key + "_" + k: v for k, v in tape.items()})
            print(len(rows), flush=True)
    if meta != pins():
        raise ValueError("changed inputs")
    packet.save(BOOK, DATA, dict(**meta, cases=rows), arrays)
    print(len(rows), sum(r["writes"] for r in rows.values()), "writes")


def load():
    yield from archive.deliveries(BOOK, DATA, pins(), inventory())


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
