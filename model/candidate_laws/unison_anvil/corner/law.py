"""Anvil with an alignment across a contact using both incident corners."""

from pathlib import Path
import sys
import numpy as np
from ...unison_tally.meters import require
from ...unison_aperture import law as base
from .. import law as recoil
from ..interference import law as phase
from ...unison_return_field.replay import release

LAW = "Unison Anvil corner"


def link(k, l, check=False):
    # From a new home at port l to the previous home at port k.
    m = np.zeros((3, 3), int)
    for s in range(3):
        m[(k - s) % 3, (l + s) % 3] = -1 if s == 0 else 1
    if check:
        # Act on each cyclic dyad. The outward normals reverse and the
        # two inward directions on the common faces remain inward.
        def triad(i):
            a, b, c = np.eye(3, dtype=int)[[i, (i + 1) % 3, (i + 2) % 3]]
            return np.stack((a, np.cross(a, b), np.cross(a, c)), axis=1)

        w = triad(k) @ np.array([[-1, 0, 0], [0, 0, -1], [0, -1, 0]]) @ triad(l).T
        require(np.array_equal(w, m), "corner")
        return w
    return m


class Field(phase.Field):
    def __init__(self, info, name, arm, check, ends):
        super().__init__(info, name, arm, check, ends)
        self.frames = []
        self.edges = {(i, j): link(i, j, check) for i in range(3) for j in range(3)}

    def crossing(self, i, j, dest, q, a, b):
        powers = recoil.Field.crossing(self, i, j, dest, q, a, b)
        if powers is None:
            return
        x, y = map(self.home[j].index, (i, dest))
        if self.last is not None and self.last != j:
            require(self.last == i, "last endpoint")
            k = self.home[i].index(j)
            self.frame = self.frame @ self.edges[k, x]
        self.last = j
        change = phase.lift(-self.frame[:, x], self.frame[:, y], self.check)
        self.pending_turn = change @ self.pending_turn
        return powers

    def transport(self):
        ordered = sorted(
            zip(self.group, self.watches_on_signals, self.frames, strict=True),
            key=lambda p: self.key(p[0]),
        )
        moved = []
        self.frames = []
        self.watches_on_signals = []
        for signal, self.active, (self.last, self.frame) in ordered:
            pulse = self.move(signal)
            if pulse is not None:
                self.watches_on_signals.append(self.active)
                self.frames.append((self.last, self.frame))
                moved.append(pulse)
        return moved

    def record(self, e):
        self.frames.extend(
            [(None, np.eye(3, dtype=int))] * (len(self.group) - len(self.frames))
        )
        return super().record(e)


def trial(name, level, seed, arm, service=None, reverse=False):
    return base.trial(name, level, seed, arm, service, reverse, apparatus=Field)


def settings(panel):
    return [
        dict(level=l, seed=s, arm=a)
        for l, s in phase.PANELS[panel]
        for a in ("native", "blind")
    ]


if __name__ == "__main__":
    root, ld = map(Path, sys.argv[1:3])
    root.mkdir(exist_ok=True, parents=True)
    for panel in sys.argv[3:] or phase.PANELS:
        release(root / panel, ld, LAW, settings(panel), trial)
