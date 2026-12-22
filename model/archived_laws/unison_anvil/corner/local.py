"""An alternative with two turn symbols and a finite memory on each charge."""

import math
from pathlib import Path
import sys
import json
import numpy as np
from ...unison_aperture import law as base
from ...unison_loom.circuit_work.release import load, compare, PIN
from ...unison_return_field.replay import label, two
from ...unison_tally.meters import require
from .. import law as recoil
from ..interference.routes import ZERO, multiply
from ..interference.table import Table
from .release import BOOK, folder, settings, corner

# From the inward direction to the previous or next port in cyclic order.
GLYPHS = ((1, 0, 0, 1), (1, 0, -1, 0))


def step(q, side, back):
    if back:
        a, b, c, d = q
        q = a, -b, d, c
    return multiply(q, GLYPHS[side])


def output(q, first, parity):
    """The first port and one parity bit recover the readout convention."""
    a, b, c, d = q
    if parity:
        b, c, d = -b, d, c
    v = [0] * 3
    v[first] = -b
    v[(first - 1) % 3] = c
    v[(first + 1) % 3] = d
    return a, *v


def minimum():
    # Allow all words on just two through-turn symbols. Every reachable
    # pair separates by some suffix if the final partition is discrete.
    states = {ZERO}
    while True:
        more = {step(q, s, False) for q in states for s in range(2)}
        if more <= states:
            break
        states |= more
    parts = {q: int(q[0] < 0) for q in states}
    sizes = [len(set(parts.values()))]
    while True:
        signatures = {
            q: (parts[q], *(parts[step(q, s, False)] for s in range(2))) for q in states
        }
        index = {v: i for i, v in enumerate(sorted(set(signatures.values())))}
        if len(index) == sizes[-1]:
            return len(states), sizes
        sizes.append(len(index))
        parts = {q: index[v] for q, v in signatures.items()}


class Local(Table):
    """Reuse the parent's flight and recoil. No frame or complex probe dynamics."""

    def transport(self):
        ordered = sorted(
            zip(self.group, self.registers, strict=True), key=lambda p: self.key(p[0])
        )
        self.registers = []
        moved = []
        for pulse, (
            self.theta,
            self.letters,
            self.first,
            self.parity,
            self.last,
        ) in ordered:
            k, _ = self.ind[pulse[0], pulse[1]]
            turn = self.turns[k, 3:, 3:].copy()
            flip = (
                self.arm == "native"
                and self.letters[0] < 0
                and k not in self.attempt
                and self.control[k, 0] != 3
            )
            if flip:
                self.turns[k, 3:, 3:] = turn[::-1]
            new = self.move(pulse)
            if flip:
                self.turns[k, 3:, 3:] = turn
            if new is not None:
                moved.append(new)
                self.registers.append(
                    (self.theta, self.letters, self.first, self.parity, self.last)
                )
        return moved

    def crossing(self, i, j, dest, q, a, b):
        powers = recoil.Field.crossing(self, i, j, dest, q, a, b)
        if powers is None:
            return
        x, y = map(self.home[j].index, (i, dest))
        if self.last is None:
            self.first = x
        else:
            require(self.last in (i, j), "contact continuity")
        back = self.last == j
        self.parity ^= back
        self.letters = step(self.letters, int((y - x) % 3 == 1), back)
        self.last = j
        return powers

    def record(self, e):
        self.registers.extend(
            [(0.0, ZERO, 0, False, None)] * (len(self.group) - len(self.registers))
        )
        self.watches_on_signals = []
        for pulse, (theta, letters, first, parity, _) in zip(
            self.group, self.registers, strict=True
        ):
            a, b, c, d = output(letters, first, parity)
            v = np.array([a - 1j * d, c - 1j * b]) / math.sqrt(
                a * a + b * b + c * c + d * d
            )
            probes = np.zeros((4, 2), complex)
            probes[0] = pulse[4][:, 0]
            probes[2] = pulse[4] @ v
            self.watches_on_signals.append(probes * np.exp(1j * theta))
        return recoil.Field.record(self, e)


def verify(root, level, seed):
    for name in ("spindle", "loom"):
        parent = folder(root, "corner", seed) / name
        rec = json.loads((parent / "manifest.json").read_bytes())
        require(
            rec["hand"] == name and rec["law"] == corner.LAW and rec["kernel"] == PIN,
            "manifest",
        )
        for spec, item in zip(settings(level, seed), rec["releases"], strict=True):
            require(all(item[k] == v for k, v in spec.items()), "booking")
            old = load(parent / label(item))
            new = base.trial(name, level, seed, item["arm"], apparatus=Local)
            compare(old, new, hands=True)
            require(two(new) == item["receivers"], "receivers")
            print(name, label(item), "agree", flush=True)


if __name__ == "__main__":
    print(minimum(), flush=True)
    for level, seed in BOOK:
        if len(sys.argv) == 2 or str(seed) in sys.argv[2:]:
            verify(Path(sys.argv[1]), level, seed)
