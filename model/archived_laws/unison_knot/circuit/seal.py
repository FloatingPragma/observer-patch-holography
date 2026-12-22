"""Symmetric opening errors and fresh final hand streams on the detour."""

from pathlib import Path
import sys
import json
import numpy as np
from ...unison_reply import packet
from .. import law, runs
from . import detour, exit as depart

HERE = detour.HERE
SEED = depart.SEED
DATA, BOOK = HERE / "seal.npz", HERE / "seal_receipts.json"
ARMS = tuple(f"{name}-{k}" for k in range(16) for name in depart.ARMS)
detector = depart.detector


class Detector:
    def __init__(self, k):
        self.later = np.random.default_rng([202612668, k])
        self.first = np.random.default_rng([SEED, 638])

    def random(self, n):
        if self.first is not None:
            draws = self.first.random(n)
            self.first = None
            return draws
        return self.later.random(n)


class Opening(depart.Opening):
    def __init__(self, case):
        name, k = case.split("-")
        super().__init__(name)
        self.k = int(k)

    def source(self, seed):
        if seed == [SEED, 638]:
            return Detector(self.k)
        return super().source(seed)

    def normal(self, *, size):
        opening = self.first
        x = super().normal(size=size)
        if opening and size == (2, 30):
            x[:, 3] = (
                np.sign(x[0, 3] - x[1, 3]) * np.pi * np.sqrt(2) * np.array([1.0, -1.0])
            )
        return x


def pins():
    return dict(
        prior=depart.pins(),
        files={k: packet.digest(HERE / k) for k in ("SEAL_PLAN.md", "seal.py")},
    )


def settle(base, name):
    actual = law.settle(0, SEED, base, source=Opening(name).source, instrument=detector)
    late = law.simulate(
        0, SEED, late=True, source=Opening(name).source, instrument=detector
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
        law=actual[0]["law"],
        info=info,
        full=full,
        seals=seals,
        terminal=terminal.tolist(),
    )
    runs.verify(row, tape, hand)
    return row, dict(hand=hand, **tape)


def generate(repo):
    meta = pins()
    cases, arrays = {}, {}
    with packet.collider(repo) as base:
        for name in ARMS:
            row, tape = settle(base, name)
            cases[name] = row
            arrays.update({name + "_" + k: v for k, v in tape.items()})
    if meta != pins():
        raise ValueError("inputs changed")
    packet.save(BOOK, DATA, dict(**meta, cases=cases), arrays)
    print({name: row["info"]["passes"] for name, row in cases.items()})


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
