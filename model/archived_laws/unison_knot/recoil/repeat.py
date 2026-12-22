"""A fresh port 5 panel and direct checks of the Knot sampling probabilities."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import gzip
import json
import sys

import numpy as np
from ...unison_reply import packet
from .. import law, runs
from . import acquire as run

HERE = run.HERE
BOOK = HERE / "repeat_receipts.json.gz"
DATA = HERE / "repeat.npz"
STEPS = 16
STREAM = 641
PANELS = ((5, -3), (5, 3))


def pins():
    return dict(
        parent=run.pins(),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "REPEAT_PLAN.md"),
    )


def cases():
    for p, j in PANELS:
        for k in range(321, 641):
            yield f"{p}/{j}/{k}", p, j, k


class Draws(run.Detector):
    def __init__(self, p, j, uniforms):
        super().__init__(p, j, STREAM, None)
        self.uniforms = uniforms

    def random(self, n):
        first = self.first is not None
        draws = super().random(n)
        if not first and self.uniforms is not None:
            draws[[2, 6]] = self.uniforms
            self.uniforms = None
        return draws


def settings(p, j, uniforms):
    base = run.settings(p, j, STREAM, None)

    def source(seed):
        if seed == [run.SEED, 638]:
            return Draws(p, j, uniforms)
        return base["source"](seed)

    return dict(source=source, instrument=base["instrument"])


def probe(folder, p, j, uniforms):
    actual = law.settle(0, run.SEED, folder, **settings(p, j, uniforms))
    other = law.simulate(0, run.SEED, late=True, **settings(p, j, uniforms))
    digest = packet.full_digest(actual)
    if actual[0] != other[0] or digest != packet.full_digest(other):
        raise ValueError("schedule")
    law.audit(*actual)
    i, t, h, s = law.deliver(*actual, 0)
    if len(h) != 2 or list(np.flatnonzero(h[1])[[2, 6]]) != [3, 12]:
        raise ValueError("draw positions")
    seals = [s]
    for site in range(1, 20):
        a, b, c, d = law.deliver(*actual, site)
        if (
            a != i
            or b.keys() != t.keys()
            or any(not np.array_equal(b[k], t[k]) for k in b)
            or not np.array_equal(c, h)
            or d["active_sha256"] != s["active_sha256"]
        ):
            raise ValueError("disagreement")
        seals.append(d)
    end = actual[2]["hand"][actual[2]["seal"] - 1, np.arange(20)]
    row = dict(
        probe=uniforms,
        info=i,
        full=digest,
        seals=seals,
        law=actual[0]["law"],
        terminal=end.tolist(),
    )
    return row, dict(hand=h, **t)


def inputs(which, mid):
    if which == "B":
        return [mid, 0.5]
    return [0.25 if which == "plus" else 0.75, mid]


def response(which, h):
    if which == "B":
        return h[1, 3]
    if h[1, 3] != (1 if which == "plus" else -1):
        raise ValueError("missed conditioning sign")
    return h[1, 12]


def blocks():
    for p, j in run.SERIES:
        for which in ("B", "plus", "minus"):
            yield p, j, which


def scan(job):
    folder, p, j, which = job
    bounds = [0.0, 1.0]
    out = []
    for n in range(STEPS):
        mid = sum(bounds) / 2
        row, t = probe(folder, p, j, inputs(which, mid))
        out.append((f"{p}/{j}/{which}/{n}", row, t))
        bounds[int(response(which, t["hand"]) < 0)] = mid
    return out


def generate(repo):
    header = pins()
    rows = {}
    parts = {}

    def store(item):
        key, r, t = item
        rows[key] = r
        for name, x in t.items():
            parts.setdefault(name, []).append(x)

    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=6) as pool:
        for item in pool.map(
            run.execute, [(folder, *case, None) for case in cases()], chunksize=4
        ):
            store(item)
        print(len(rows), "regular settlements", flush=True)
        for group in pool.map(scan, [(folder, *block) for block in blocks()]):
            for item in group:
                store(item)
    if pins() != header:
        raise ValueError("changed source")
    arrays = {name: np.concatenate(x) for name, x in parts.items()}
    if BOOK.exists() or DATA.exists():
        with np.load(DATA, allow_pickle=False) as data:
            if set(data.files) != set(arrays):
                raise ValueError("channels")
            for name, x in arrays.items():
                np.testing.assert_array_equal(x, data[name], strict=True)
        if json.loads(gzip.decompress(BOOK.read_bytes())) != dict(
            **header, file=packet.digest(DATA), cases=rows
        ):
            raise ValueError("receipts")
    else:
        np.savez_compressed(DATA, **arrays)
        doc = dict(**header, file=packet.digest(DATA), cases=rows)
        BOOK.write_bytes(
            gzip.compress(json.dumps(doc, separators=(",", ":")).encode(), mtime=0)
        )
    print(len(rows), "settled", len(arrays["hand"]), "writes")


def load():
    meta = json.loads(gzip.decompress(BOOK.read_bytes()))
    rows = meta.pop("cases")
    names = list(cases()) + [
        (f"{p}/{j}/{w}/{n}", p, j, w) for p, j, w in blocks() for n in range(STEPS)
    ]
    if meta != dict(**pins(), file=packet.digest(DATA)) or list(rows) != [
        key for key, *_ in names
    ]:
        raise ValueError("protocol")
    with np.load(DATA, allow_pickle=False) as stored:
        data = dict(stored)
    if any(len(v) != 2 * len(rows) for v in data.values()):
        raise ValueError("length")
    for idx, (key, p, j, block) in enumerate(names):
        row = rows[key]
        t = {k: v[2 * idx : 2 * idx + 2] for k, v in data.items()}
        h = t.pop("hand")
        if row["law"] != law.LAW or row["info"]["passes"] != 2:
            raise ValueError("law or writes")
        runs.verify(row, t, h)
        yield p, j, block, row["probe"], (row["info"], t, h)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
