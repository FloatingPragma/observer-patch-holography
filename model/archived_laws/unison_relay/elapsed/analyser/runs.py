"""Retain the original free path, vary one later rotation on the hand at 5."""

from concurrent.futures import ProcessPoolExecutor
from itertools import product
import json
from pathlib import Path
import sys
import numpy as np

from ....unison_reply import packet, front
from ... import acquire, return_path, law
from ...watch import runs as archive

HERE = Path(__file__).parent
SEED = return_path.SEED
DEPTH = 18
SHIFT = 3 * np.pi / 2
TRAIN = (HERE / "scan_receipts.json", HERE / "scan.npz")
TEST = (HERE / "fourth_receipts.json", HERE / "fourth.npz")


def groups(test):
    return product((0, 1), (3,) if test else (0, 1, 2))


def series(setting, j):
    for n in range(1, DEPTH + 1):
        yield f"{setting}-{j}-{n}", setting, j, n


def cases(test):
    for group in groups(test):
        yield from series(*group)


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
            if self.k == 3:
                x[0, 21] += self.setting * SHIFT * np.sqrt(2)
        return x


class Detector:
    def __init__(self, u):
        self.raw = np.random.default_rng([SEED, 638])
        self.u = u
        self.k = 0

    def random(self, n):
        x = self.raw.random(n)
        self.k += 1
        if self.k == 3:
            if n != 5:
                raise ValueError("detector mask")
            x[1] = self.u
        return x


def original():
    with np.load(acquire.DATA, allow_pickle=False) as f:
        return packet.unpack(f, "relay-2025012-1")


def check(setting, arm, ref):
    i, t, h = arm
    ii, tt, hh = ref
    for key in ("initial_loads", "faces", "partners", "ballots", "neighbors"):
        if i[key] != ii[key]:
            raise ValueError("opening")
    np.testing.assert_array_equal(front._words(i)[:3], front._words(ii)[:3])
    for field in tt:
        expect = tt[field][:3].copy()
        if field == "lo" and setting:
            expect[2, 21] += np.sqrt(12) * SHIFT
            np.testing.assert_allclose(t[field][:3], expect, atol=1e-13, rtol=0)
        else:
            np.testing.assert_array_equal(t[field][:3], expect)
    np.testing.assert_array_equal(np.flatnonzero(h[2]), [2, 5, 11, 13, 14])
    same = h[:3].copy()
    same[2, 5] = hh[2, 5]
    np.testing.assert_array_equal(same, hh[:3])
    if t["lo"][2, 21] <= t["hi"][2, 21]:
        raise ValueError("changed order")


def execute(folder, setting, j, u):
    def source(seed):
        if seed == SEED:
            return Offer(setting)
        if seed == [SEED, 638]:
            return Detector(u)
        raise ValueError("stream")

    opts = dict(source=source, phase=(3, j * np.pi / 2))
    a = law.settle(0, SEED, folder, **opts)
    b = law.simulate(0, SEED, late=True, **opts)
    full = packet.full_digest(a)
    if a[0] != b[0] or full != packet.full_digest(b):
        raise ValueError("legal order")
    law.audit(*a)
    i, t, h, first = law.deliver(*a, 0)
    seals = [first]
    for peer in range(1, 20):
        other, x, y, s = law.deliver(*a, peer)
        if other != i or s["active_sha256"] != first["active_sha256"]:
            raise ValueError("delivery")
        np.testing.assert_array_equal(y, h, strict=True)
        for k in t:
            np.testing.assert_array_equal(x[k], t[k], strict=True)
        seals.append(s)
    if "seed" in i:
        raise ValueError("seed")
    return (i, t, h), dict(full=full, seals=seals, uniform=u, writes=len(h))


def batch(job):
    folder, (setting, j) = job
    lo, hi = 0.0, 1.0
    rows = []
    ref = original()
    for name, *_ in series(setting, j):
        u = (lo + hi) / 2
        arm, row = execute(folder, setting, j, u)
        check(setting, arm, ref)
        i, t, h = arm
        rows.append(
            (name, row, dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t))
        )
        if h[2, 5] > 0:
            lo = u
        else:
            hi = u
    return rows


def pins(test):
    return dict(
        previous=acquire.pins(),
        parent=packet.digest(acquire.BOOK),
        data=packet.digest(acquire.DATA),
        source=return_path.pins(),
        plan=packet.digest(HERE / "PLAN.md"),
        driver=packet.digest(Path(__file__)),
        training=packet.digest(TRAIN[0]) if test else None,
    )


def generate(repo, test):
    pin = pins(test)
    rows, arrays = {}, {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=3) as pool:
        for group in pool.map(batch, [(folder, g) for g in groups(test)]):
            for key, row, arm in group:
                rows[key] = row
                arrays.update({key + "_" + field: x for field, x in arm.items()})
    if pins(test) != pin:
        raise ValueError("inputs changed")
    packet.save(*(TEST if test else TRAIN), dict(**pin, cases=rows), arrays)
    print(len(rows), sum(x["writes"] for x in rows.values()), "writes")


def load(test):
    yield from archive.deliveries(*(TEST if test else TRAIN), pins(test), cases(test))


def brackets(test):
    rows = json.loads((TEST if test else TRAIN)[0].read_bytes())["cases"]
    ref = original()
    result = {}
    for (name, setting, j, n), (key, arm) in zip(cases(test), load(test), strict=True):
        if n == 1:
            lo, hi = 0.0, 1.0
        u = (lo + hi) / 2
        if name != key or rows[name]["uniform"] != u:
            raise ValueError("bisection")
        check(setting, arm, ref)
        if arm[2][2, 5] > 0:
            lo = u
        else:
            hi = u
        if n == DEPTH:
            result[setting, j] = [lo, hi]
    return result


if __name__ == "__main__":
    generate(Path(sys.argv[1]), {"scan": False, "fourth": True}[sys.argv[2]])
