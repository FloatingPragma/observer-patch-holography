"""Four controlled sharp measurements on the two returning hands."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
import json
import numpy as np

from ...chime import ports
from ...unison_reply import packet
from .. import runs, law
from . import returning as parent

HERE = parent.HERE
BOOK, DATA = HERE / "clock_receipts.json", HERE / "clock.npz"
STEPS = 18
SEED = parent.SEED
GROUPS = [(route, j) for route in ("short", "long") for j in range(4)]
ARMS = tuple(f"{route}-{j}-{k}" for route, j in GROUPS for k in range(STEPS))
axis = np.r_[ports.N[1], 0.0, 0.0]
tan = np.eye(5)[0] - axis[0] * axis
RAYS = [
    (axis + c * v) / np.sqrt(2)
    for v in (tan / np.linalg.norm(tan), np.eye(5)[3])
    for c in (1, -1j)
]


class Detector(parent.Detector):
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
    def __init__(self, route, probe):
        super().__init__(f"{route}-128", probe)

    def source(self, seed):
        if seed == [SEED, 638]:
            return Detector(self.k, self.probe)
        return super().source(seed)


def pins():
    return dict(
        prior=parent.pins(),
        files={k: packet.digest(HERE / k) for k in ("CLOCK_PLAN.md", "clocks.py")},
    )


def settle(job):
    base, name, probe = job
    route, setting, _ = name.split("-")

    def detector(write, site):
        if write == 2 and site in (6, 13):
            return RAYS[int(setting)]
        return parent.detector(write, site)

    actual = law.settle(
        0, SEED, base, source=Opening(route, probe).source, instrument=detector
    )
    late = law.simulate(
        0, SEED, late=True, source=Opening(route, probe).source, instrument=detector
    )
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
    folder, route, j = job
    bands = np.array([[0.0, 1.0], [0.0, 1.0]])
    rows = []
    for k in range(STEPS):
        mid = bands.mean(axis=1)
        row = settle((folder, f"{route}-{j}-{k}", mid.tolist()))
        rows.append(row)
        h = row[2]["hand"][1]
        if list(np.flatnonzero(h)) != [6, 12, 13, 17]:
            raise ValueError("sites changed")
        bands[[0, 1], (h[[6, 13]] < 0).astype(int)] = mid
    return rows


def generate(repo):
    meta = pins()
    cases, arrays = {}, {}
    with packet.collider(repo) as base, ProcessPoolExecutor(max_workers=4) as pool:
        for group in pool.map(scan, [(base, *x) for x in GROUPS]):
            for name, case, parts in group:
                cases[name] = case
                arrays.update({name + "_" + k: v for k, v in parts.items()})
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
