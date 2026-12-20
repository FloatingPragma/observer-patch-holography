"""Test one return on the detour. All measurements run to consent."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
import json
import numpy as np
from ...unison_reply import packet
from .. import law, runs
from . import seal, exit as depart

HERE = seal.HERE
SEED = seal.SEED
DATA, BOOK = HERE / "return.npz", HERE / "return_receipts.json"
N, STEPS = 128, 18
ARMS = tuple(f"{name}-{k}" for k in range(N + STEPS) for name in depart.ARMS)


class Detector(seal.Detector):
    def __init__(self, k, probe):
        super().__init__(k)
        self.later = np.random.default_rng([202612669, k])
        self.probe = probe

    def random(self, n):
        first = self.first is not None
        x = super().random(n)
        if not first and self.probe is not None:
            x[0] = self.probe
            self.probe = None
        return x


class Opening(seal.Opening):
    def __init__(self, name, probe):
        super().__init__(name)
        self.probe = probe
        self.k = min(N, self.k)

    def source(self, seed):
        if seed == [SEED, 638]:
            return Detector(self.k, self.probe)
        return super().source(seed)

    def normal(self, *, size):
        returning = not self.first and self.second and size == (2, 30)
        x = super().normal(size=size)
        if returning:
            common = np.random.default_rng(
                [202612670, self.k, int(self.long)]
            ).normal() / np.sqrt(2)
            x[:, 22] = common + np.sqrt(2) * np.pi * np.array([-1.0, 1.0])
            x[0, 20] = x[1, 20] + 2 * np.pi * np.sqrt(2)
        return x


def detector(write, site):
    if site != 6:
        return depart.detector(write, site)


def pins():
    return dict(
        prior=seal.pins(),
        files={k: packet.digest(HERE / k) for k in ("RETURN_PLAN.md", "returning.py")},
    )


def settle(job):
    base, name, probe = job
    actual = law.settle(
        0, SEED, base, source=Opening(name, probe).source, instrument=detector
    )
    late = law.simulate(
        0, SEED, late=True, source=Opening(name, probe).source, instrument=detector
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
    base, name = job
    a, b = 0.0, 1.0
    rows = []
    for k in range(N, N + STEPS):
        mid = (a + b) / 2
        entry = settle((base, f"{name}-{k}", mid))
        rows.append(entry)
        if entry[2]["hand"][1, 6] > 0:
            a = mid
        else:
            b = mid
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
        short, long = pool.map(scan, [(base, key) for key in depart.ARMS])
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
