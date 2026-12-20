"""An extra terminal port setting on the complete ambiguous subset."""

import json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import sys
import numpy as np

from ...unison_reply import front, packet
from .. import law
from ..watch import runs as watch
from . import runs, alternatives as alt

HERE = runs.HERE
BOOK, DATA = HERE / "angle_receipts.json", HERE / "angle.npz"


class Inputs:
    def __init__(self, seed, c):
        self.rng = np.random.default_rng(seed)
        self.config = c
        self.turn = 0

    def __getattr__(self, key):
        return getattr(self.rng, key)

    def normal(self, *, size):
        x = self.rng.normal(size=size)
        if size == (2, 30):
            self.turn += 1
            c = self.config
            if self.turn == 2:
                x[c["who"], c["edge"]] += c["change"]
        return x


def match(arm, original, a):
    i, t, h = arm
    pre, old, sign = original
    for field in ("initial_loads", "faces", "neighbors", "ballots", "partners"):
        if i[field] != pre[field]:
            raise ValueError("preparation")
    np.testing.assert_array_equal(h[0], sign[0])
    np.testing.assert_array_equal(front._words(i)[:2], front._words(pre)[:2])
    for name in old:
        end = 1 if name in ("lo", "hi") else 2
        np.testing.assert_array_equal(t[name][:end], old[name][:end])
    c = alt.setting(original, a)
    for j, name in enumerate(("lo", "hi")):
        change = np.zeros(30)
        if j == c["who"]:
            change[c["edge"]] = np.sqrt(6) * c["change"]
        np.testing.assert_allclose(
            t[name][1] - old[name][1], change, atol=1e-13, rtol=0
        )
    np.testing.assert_array_equal(t["lo"][1] > t["hi"][1], old["lo"][1] > old["hi"][1])
    if abs(h[1, a]) != 1:
        raise ValueError("target missed")


def batch(job):
    folder, seed, a, original = job
    c = alt.setting(original, a)
    config = runs.settings(original, a)
    lo, hi = 0.0, 1.0
    out = []
    for name, *_ in runs.series(seed, a, 0):
        u = (lo + hi) / 2

        def source(stream):
            if stream == seed:
                return Inputs(seed, c)
            if stream == [seed, 638]:
                return runs.Detector(stream, config, u)
            raise ValueError("unknown stream")

        raw = law.settle(0, seed, folder, source=source)
        late = law.simulate(0, seed, late=True, source=source)
        full = packet.full_digest(raw)
        if raw[0] != late[0] or full != packet.full_digest(late):
            raise ValueError("opposite order")
        law.audit(*raw)
        i, t, h, seal = law.deliver(*raw, 0)
        match((i, t, h), original, a)
        seals = [seal]
        for who in range(1, 20):
            m, x, y, tag = law.deliver(*raw, who)
            if m != i or "seed" in m or tag["active_sha256"] != seal["active_sha256"]:
                raise ValueError("delivery")
            np.testing.assert_array_equal(y, h, strict=True)
            for key in t:
                np.testing.assert_array_equal(x[key], t[key], strict=True)
            seals.append(tag)
        out.append(
            (
                name,
                dict(full=full, uniform=u, writes=len(h), seals=seals),
                dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t),
            )
        )
        if h[1, a] > 0:
            lo = u
        else:
            hi = u
    return out


def pins():
    return dict(
        previous=runs.pins(True),
        held=packet.digest(runs.HOLD),
        driver=packet.digest(Path(__file__)),
        forecast=packet.digest(alt.EXTRA),
        plan=packet.digest(HERE / "EXTRA_PLAN.md"),
        analysis=packet.digest(HERE / "alternatives.py"),
    )


def generate(repo):
    before = pins()
    if alt.forecast() != json.loads(alt.EXTRA.read_bytes()):
        raise ValueError("changed predictions")
    arrays, rows = {}, {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=6) as pool:
        jobs = [(folder, seed, a, arm) for seed, a, b, arm, row in alt.options()]
        for group in pool.map(batch, jobs):
            for name, row, tape in group:
                rows[name] = row
                arrays.update({name + "_" + k: v for k, v in tape.items()})
    if before != pins():
        raise ValueError("changed inputs")
    packet.save(BOOK, DATA, dict(**before, cases=rows), arrays)
    print(len(rows), sum(r["writes"] for r in rows.values()), "writes")


def read():
    cases = json.loads(BOOK.read_bytes())["cases"]
    options = list(alt.options())
    inventory = [
        case for seed, a, b, arm, row in options for case in runs.series(seed, a, 0)
    ]
    history = watch.deliveries(BOOK, DATA, pins(), inventory)
    inputs = {seed: arm for seed, a, b, arm, row in options}
    for (name, seed, a, j, k), (key, arm) in zip(inventory, history, strict=True):
        if k == 1:
            lo, hi = 0.0, 1.0
        if name != key or cases[name]["uniform"] != (lo + hi) / 2:
            raise ValueError("probe")
        match(arm, inputs[seed], a)
        if arm[2][1, a] > 0:
            lo = (lo + hi) / 2
        else:
            hi = (lo + hi) / 2
        if k == runs.N:
            yield seed, arm, (lo, hi)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
