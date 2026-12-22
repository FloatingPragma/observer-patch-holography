"""Read one intact return with three local changes of measurement setting."""

from concurrent.futures import ProcessPoolExecutor
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from ....unison_reply import packet
from ... import law
from ...watch import runs as archive
from ..intact import runs as old

HERE = Path(__file__).parent
N = 26
SEED = 202612444
TRAIN = HERE / "receipts.json", HERE / "gates.npz"
HELD = HERE / "held_receipts.json", HERE / "held.npz"
ALL = [f"{k:03b}" for k in range(8)]
# First write-two slot is on seam 8. Then 1–5 and 5–15.
EDGES = ((0, 8), (1, 5), (0, 21))


def origin():
    (arm,) = [arm for key, a, b, arm in old.panel() if (key, a, b) == (SEED, 5, 10)]
    return arm


def jobs(held):
    return product(ALL[-1:] if held else ALL[:-1], range(3))


def series(setting, j):
    for k in range(1, N + 1):
        yield f"{setting}-{j}-{k}", setting, j, k


def cases(held):
    for setting, j in jobs(held):
        yield from series(setting, j)


class Offer:
    def __init__(self, setting):
        self.raw = np.random.default_rng(SEED)
        self.setting = setting
        self.k = 0

    def __getattr__(self, name):
        return getattr(self.raw, name)

    def normal(self, *, size):
        x = self.raw.normal(size=size)
        if size == (2, 30):
            self.k += 1
            if self.k == 2:
                for bit, (r, e) in zip(self.setting, EDGES, strict=True):
                    if bit == "1":
                        x[r, e] += np.sqrt(2) * np.pi
        return x


def check(arm, ref, setting):
    i, t, h = arm
    _, u, _ = ref
    if len(h) != 3 or list(t["lab"][1, 5]) != [19, 1, 15]:
        raise ValueError("duration or order")
    for r, name in enumerate(("lo", "hi")):
        wanted = u[name].copy()
        for bit, (side, e) in zip(setting, EDGES, strict=True):
            if r == side and bit == "1":
                wanted[1, e] += np.sqrt(12) * np.pi
        np.testing.assert_allclose(t[name], wanted, rtol=0, atol=1e-13)
    np.testing.assert_array_equal(t["lo"] > t["hi"], u["lo"] > u["hi"])
    old.same(ref, (i, dict(t, lo=u["lo"], hi=u["hi"]), h), 10)


def execute(folder, ref, setting, j, u):
    def source(stream):
        if stream == SEED:
            return Offer(setting)
        if stream == [SEED, 638]:
            return old.Detector(stream, old.settings(ref, 10), u)
        raise ValueError("stream")

    opts = dict(phase=(5, j * np.pi / 2), source=source)
    raw = law.settle(0, SEED, folder, **opts)
    late = law.simulate(0, SEED, late=True, **opts)
    full = packet.full_digest(raw)
    if raw[0] != late[0] or full != packet.full_digest(late):
        raise ValueError("service")
    law.audit(*raw)
    i, t, h, seal = law.deliver(*raw, 0)
    if "seed" in i:
        raise ValueError("seed")
    check((i, t, h), ref, setting)
    seals = [seal]
    for who in range(1, 20):
        info, meter, sign, tag = law.deliver(*raw, who)
        if info != i or tag["active_sha256"] != seal["active_sha256"]:
            raise ValueError("disagreement")
        np.testing.assert_array_equal(sign, h, strict=True)
        for key in t:
            np.testing.assert_array_equal(meter[key], t[key], strict=True)
        seals.append(tag)
    return (
        dict(full=full, uniform=u, writes=len(h), seals=seals),
        dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t),
    )


def batch(job):
    folder, ref, setting, j = job
    a, b = 0.0, 1.0
    out = []
    for name, *_ in series(setting, j):
        u = (a + b) / 2
        row, tape = execute(folder, ref, setting, j, u)
        if tape["hand"][2, 10] > 0:
            a = u
        else:
            b = u
        out.append((name, row, tape))
    return out


def pins(held):
    tag = dict(
        previous=old.pins(True),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "PLAN.md"),
    )
    if held:
        tag.update(
            training=packet.digest(TRAIN[0]),
            forecast=packet.digest(HERE / "forecast.json"),
            reader=packet.digest(HERE / "inverse.py"),
        )
    return tag


def generate(repo, held):
    meta = pins(held)
    rows, arrays = {}, {}
    ref = origin()
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=6) as pool:
        for group in pool.map(batch, ((folder, ref, s, j) for s, j in jobs(held))):
            for name, row, tape in group:
                rows[name] = row
                arrays.update({name + "_" + k: v for k, v in tape.items()})
            print(len(rows), flush=True)
    if meta != pins(held):
        raise ValueError("inputs changed")
    book, data = HELD if held else TRAIN
    packet.save(book, data, dict(**meta, cases=rows), arrays)
    print(len(rows), sum(r["writes"] for r in rows.values()), "writes")


def brackets(held):
    book, data = HELD if held else TRAIN
    meta = json.loads(book.read_bytes())["cases"]
    ref = origin()
    records = archive.deliveries(book, data, pins(held), cases(held))
    result, sample = {}, {}
    for (name, s, j, k), (key, arm) in zip(cases(held), records, strict=True):
        check(arm, ref, s)
        if k == 1:
            a, b = 0.0, 1.0
            sample[s] = arm
        u = (a + b) / 2
        if key != name or meta[name]["uniform"] != u:
            raise ValueError("probe input")
        if arm[2][2, 10] > 0:
            a = u
        else:
            b = u
        if k == N:
            result.setdefault(s, []).append([a, b])
    return result, sample


if __name__ == "__main__":
    if sys.argv[2] not in ("train", "held"):
        raise ValueError("panel")
    generate(Path(sys.argv[1]), sys.argv[2] == "held")
