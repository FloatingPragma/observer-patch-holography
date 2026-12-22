"""Repeat the detour with the double one home farther away."""

from pathlib import Path
import json
import sys
import numpy as np
from ...unison_reply import packet
from .. import runs, law
from . import detour

HERE = detour.HERE
DATA, BOOK = HERE / "spaced.npz", HERE / "spaced_receipts.json"
SEED = detour.SEED
ARMS = detour.ARMS


class Opening(detour.Opening):
    def integers(self, top, *, size):
        x = super().integers(top, size=size)
        x[12], x[13] = 1, 6
        return x

    def normal(self, *, size):
        x = self.base.normal(size=size)
        if size != (2, 30) or not self.first:
            return x
        self.first = False
        winner = {
            tuple(sorted([a, b])): b
            for path in (detour.SHORT, detour.LONG)
            for a, b in zip(path, path[1:])
        }
        if self.long:
            winner[3, 4] = 3
        for e, pair in enumerate(detour.contacts()):
            high = 13 if 13 in pair else winner.get(pair)
            if len(set(pair) & detour.TRACK) == 1:
                (high,) = set(pair) - detour.TRACK
            if high is None:
                high = pair[int(x[0, e] < x[1, e])]
            sign = 1 if high == pair[0] else -1
            x[0, e] = x[1, e] + sign * 2 * np.pi * np.sqrt(2)
        return x


def pins():
    return dict(
        prior=detour.pins(),
        files={k: packet.digest(HERE / k) for k in ("SPACING_PLAN.md", "spaced.py")},
    )


def settle(base, name):
    actual = law.settle(0, SEED, base, source=Opening(name).source)
    late = law.simulate(0, SEED, late=True, source=Opening(name).source)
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
