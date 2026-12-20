"""Separate the last current from both prior loops."""

import json
from pathlib import Path
import sys

import numpy as np
from ...unison_reply import packet
from .. import law, runs
from . import detour, spaced

HERE = detour.HERE
DATA, BOOK = HERE / "exit.npz", HERE / "exit_receipts.json"
SEED = detour.SEED
ARMS = detour.ARMS


class Opening(spaced.Opening):
    second = True

    def normal(self, *, size):
        later = not self.first
        x = super().normal(size=size)
        if size == (2, 30) and later and self.second:
            self.second = False
            loads = np.ones(20)
            loads[list(detour.TRACK - {0})] = 0
            loads[13] = 2
            for e, (a, b) in enumerate(detour.contacts()):
                diff = loads[a] - loads[b]
                if (a, b) == (12, 13):
                    diff = 1
                if diff == 0:
                    diff = x[0, e] - x[1, e]
                x[0, e] = x[1, e] + np.sign(diff) * 2 * np.pi * np.sqrt(2)
        return x


def detector(write, site):
    if write == 2:
        return np.eye(5, dtype=complex)[3]


def pins():
    return dict(
        prior=spaced.pins(),
        files={k: packet.digest(HERE / k) for k in ("EXIT_PLAN.md", "exit.py")},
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
