"""Full paired runs, axial detectors throughout or two phase analysers at close two."""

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
BOOK = HERE / "matched_receipts.json.gz"
DATA = HERE / "matched.npz"


def pins():
    return dict(
        parent=run.pins(),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "MEMORY_PLAN.md"),
    )


def cases():
    for k in range(1000, 1096):
        for control in (False, True):
            for j in (-1, 1):
                yield f"{k}/{int(control)}/{j}", j, k, control


class Meter(run.Drive):
    def __init__(self, j, k):
        super().__init__(1, j, k)
        self.new = run.stream(1, 0, k, 0)

    def normal(self, *, size):
        x = super().normal(size=size)
        if size == 30 and self.count == 1:
            x[14] -= 1 / np.sqrt(3)
        return x


def settings(j, k, control):
    def source(seed):
        if seed == run.SEED:
            return Meter(j, k)
        if seed == [run.SEED, 638]:
            return run.Detector(1, 0, k, None)
        raise ValueError("draw stream")

    def instrument(write, site):
        if control and write == 2:
            if site == 12:
                return run.T
            if site == 3:
                return (run.T + 1j * run.D) / np.sqrt(2)
        return run.AXIS

    return dict(source=source, instrument=instrument)


def execute(job):
    folder, key, j, k, control = job
    actual = law.settle(0, run.SEED, folder, **settings(j, k, control))
    other = law.simulate(0, run.SEED, late=True, **settings(j, k, control))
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
        control=control,
        info=i,
        full=digest,
        seals=seals,
        law=actual[0]["law"],
        terminal=end.tolist(),
    )
    return key, row, dict(hand=h, **t)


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
            execute, [(folder, *case) for case in cases()], chunksize=4
        ):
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
    doc = json.loads(gzip.decompress(BOOK.read_bytes()))
    rows = doc.pop("cases")
    if doc != dict(**pins(), file=packet.digest(DATA)) or list(rows) != [
        key for key, *_ in cases()
    ]:
        raise ValueError("protocol")
    with np.load(DATA, allow_pickle=False) as stored:
        data = dict(stored)
    if any(len(v) != 2 * len(rows) for v in data.values()):
        raise ValueError("length")
    for idx, (key, j, k, control) in enumerate(cases()):
        row = rows[key]
        t = {label: v[2 * idx : 2 * idx + 2] for label, v in data.items()}
        h = t.pop("hand")
        if (
            row["law"] != law.LAW
            or row["info"]["passes"] != 2
            or row["control"] != control
        ):
            raise ValueError("law, duration or control")
        runs.verify(row, t, h)
        yield j, k, control, (row["info"], t, h), np.array(row["terminal"])


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
