"""Independent terminal and second active draws with all native detectors."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
import json
import numpy as np


from ...unison_reply import packet
from .. import runs, law
from . import returning as parent

HERE = parent.HERE
BOOK, DATA = HERE / "native_receipts.json", HERE / "native.npz"
SEED = parent.SEED
N, STEPS = 320, 18
ARMS = tuple(f"{route}-{k}" for k in range(N + STEPS) for route in ("short", "long"))


class Detector(parent.Detector):
    def __init__(self, route, k, probe):
        super().__init__(k, probe)
        self.later = np.random.default_rng([202612671, int(route == "long"), k])

    def random(self, n):
        if self.first is not None or self.probe is None:
            return super().random(n)
        if n != 4:
            raise ValueError("four detectors required")
        x = self.later.random(n)
        x[[0, 2]] = self.probe
        self.probe = None
        return x


class Opening(parent.Opening):
    def __init__(self, name, probe):
        self.route, k = name.split("-")
        self.index = min(N, int(k))
        super().__init__(f"{self.route}-128", probe)

    def source(self, seed):
        if seed == [SEED, 638]:
            return Detector(self.route, self.index, self.probe)
        return super().source(seed)


def pins():
    if (
        packet.digest(HERE / "clock_read.json")
        != "4638181dbea1eb4f88118cea0187222b3ad27dc9c1e79b7590e234b5d0cd3b12"
    ):
        raise ValueError("different forecast")
    return dict(
        prior=parent.pins(),
        files={
            k: packet.digest(HERE / k)
            for k in (
                "NATIVE_PLAN.md",
                "native.py",
                "clock_read.json",
                "clock_read.py",
                "clocks.py",
                "clock_receipts.json",
            )
        },
    )


def settle(job):
    base, name, probe = job
    actual = law.settle(0, SEED, base, source=Opening(name, probe).source)
    late = law.simulate(0, SEED, late=True, source=Opening(name, probe).source)
    full = packet.full_digest(actual)
    if actual[0] != late[0] or packet.full_digest(late) != full:
        raise ValueError("service order")
    law.audit(*actual)
    info, tape, hand, first = law.deliver(*actual, 0)
    seals = [first]
    for home in range(1, 20):
        other, readings, signs, seal = law.deliver(*actual, home)
        if info != other or tape.keys() != readings.keys():
            raise ValueError("disagreement")
        np.testing.assert_array_equal(hand, signs, strict=True)
        for k in tape:
            np.testing.assert_array_equal(tape[k], readings[k], strict=True)
        seals.append(seal)
    book = actual[2]
    terminal = book["hand"][book["seal"] - 1, np.arange(20)]
    row = dict(
        probe=probe,
        law=actual[0]["law"],
        info=info,
        full=full,
        seals=seals,
        terminal=terminal.tolist(),
    )
    runs.verify(row, tape, hand)
    return name, row, dict(hand=hand, **tape)


def scan(job):
    folder, route = job
    bands = np.array([[0.0, 1.0], [0.0, 1.0]])
    rows = []
    for k in range(N, N + STEPS):
        mid = bands.mean(axis=1)
        row = settle((folder, f"{route}-{k}", mid.tolist()))
        rows.append(row)
        h = row[2]["hand"][1]
        if list(np.flatnonzero(h)) != [6, 12, 13, 17]:
            raise ValueError("sites changed")
        bands[[0, 1], (h[[6, 13]] < 0).astype(int)] = mid
    return rows


def generate(repo):
    meta = pins()
    cases, arrays = {}, {}

    def store(row):
        name, case, parts = row
        cases[name] = case
        arrays.update({name + "_" + k: v for k, v in parts.items()})

    with packet.collider(repo) as base, ProcessPoolExecutor(max_workers=4) as pool:
        for row in pool.map(
            settle, [(base, key, None) for key in ARMS[: 2 * N]], chunksize=4
        ):
            store(row)
        short, long = pool.map(scan, [(base, key) for key in ("short", "long")])
        for a, b in zip(short, long, strict=True):
            store(a)
            store(b)
    if meta != pins():
        raise ValueError("changed inputs")
    packet.save(BOOK, DATA, dict(**meta, cases=cases), arrays)
    print(len(cases), "settled")


def load():
    header = json.loads(BOOK.read_bytes())
    cases = header.pop("cases")
    if header != dict(**pins(), file=packet.digest(DATA)) or tuple(cases) != ARMS:
        raise ValueError("receipts")
    with np.load(DATA, allow_pickle=False) as data:
        for name, row in cases.items():
            if row["law"] != law.LAW:
                raise ValueError("law")
            tape = {
                k[len(name) + 1 :]: data[k]
                for k in data.files
                if k.startswith(name + "_")
            }
            h = tape.pop("hand")
            runs.verify(row, tape, h)
            yield name, (row["info"], tape, h)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
