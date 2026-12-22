"""An experimental wave memory on a Spindle or Loom repair."""

from pathlib import Path
import sys
import numpy as np
from model.candidate_laws.unison_tally.meters import Watches, require
from model.candidate_laws.unison_loom import law as loom
from model.candidate_laws.unison_spindle.law import Spindle, STEP, G
from model.candidate_laws.unison import versions
from .replay import release

LAW = "Return field"

FINE = 1_000_000
OFFSET = np.array([0, 1, -1]) / 64
PANELS = {
    "pilot": [(0, 60191), (0, 61191), (1, 60192), (1, 61192)],
    "live": [(l, seed + l + 1) for l in (1, 2) for seed in range(62190, 65191, 1000)],
}


def clock(name):
    step = STEP[:3, :3] if name == "spindle" else np.eye(3)
    plane = G[:3, :3]
    axial = np.eye(3) - plane
    phase = np.trace(plane @ step) / 2 * np.trace(axial @ step).conjugate()
    require(abs(abs(phase) - 1) < 1e-13, "native relative turn")
    return phase * np.exp(-1j * OFFSET)


def digit(y):
    require(np.max(abs(y.imag)) < 1e-8, "lost conjugate")
    value = np.rint(FINE * y.real)
    require(np.max(abs(value)) < 2**31, "meter overflow")
    return value.astype("<i4")


class Field:
    def __init__(self, info, name, reverse):
        self.home = info["neighbors"]
        n = len(self.home)
        self.watch = Watches(info, 1, reverse, 4)
        self.reverse = reverse
        y = np.array(info["initial_loads"], float) - 1
        self.norm = 5 * np.sum(y * y)
        if reverse:
            self.outer = np.tile(y[:, None, None], (1, 3, 3))
            self.inner = np.tile(y[:, None], (1, 3)).astype(complex)
            self.turn = np.exp(
                -1j * (OFFSET + (versions.THETA if name == "spindle" else 0))
            )
            self.pairs = [
                (h, i, z, self.home[z].index(h))
                for h in reversed(range(n))
                for i, z in enumerate(self.home[h])
                if h < z
            ]
        else:
            self.word = np.tile(y[:, None, None], (1, 5, 3)).astype(complex)
            self.turn = clock(name)
            self.peer = np.array(self.home)
            self.direction = np.array(
                [
                    [self.home[z].index(h) for z in row]
                    for h, row in enumerate(self.home)
                ]
            )
        self.rows = []

    def forward(self):
        incoming = self.word
        outgoing = 2 * incoming.mean(axis=1, keepdims=True) - incoming
        incoming[:, :3] = outgoing[self.peer, self.direction]
        incoming[:, 3] = self.turn * outgoing[:, 4]
        incoming[:, 4] = self.turn.conj() * outgoing[:, 3]
        require(
            np.max(abs((abs(incoming) ** 2).sum((0, 1)) - self.norm)) < 1e-6, "work"
        )
        return incoming.mean(axis=1)

    def backward(self):
        def read():
            return (self.outer.sum(axis=1) + 2 * self.inner.real) / 5

        echo = 2 * read()
        self.inner = (echo - self.inner.conj()) * self.turn
        self.outer = echo[:, None] - self.outer
        for h, i, z, j in self.pairs:
            self.outer[h, i], self.outer[z, j] = (
                self.outer[z, j].copy(),
                self.outer[h, i].copy(),
            )
        return read()

    def commit(self):
        lab, display = self.watch.calibrate()
        y = self.backward() if self.reverse else self.forward()
        if self.watch.index >= 2:
            lab[:, -4] = display[0]
            lab[:, -3:] = digit(y)
        self.rows.append(lab)
        return lab


def trial(name, level, seed, service=None, reverse=False):
    base, stream = {"spindle": (Spindle, 638), "loom": (loom.Loom, 637)}[name]

    class Record(base):
        def __init__(self, info, *args):
            super().__init__(info, *args)
            state["field"] = Field(info, name, reverse)

        def repair(self, codes, lo, hi, rate, close, flag):
            super().repair(codes, lo, hi, rate, close, flag, state["field"].commit())

    state = {}
    sample = loom.simulate(
        level, seed, exchange=Record, hand_stream=stream, collider=service
    )
    field = state["field"]
    n = len(field.home)
    sample[1]["lab"] = (
        np.stack(field.rows) if field.rows else np.zeros((0, n, 8 + n), dtype="<i4")
    )
    versions.audit(*sample)
    return sample


def two(sample):
    return [
        observer.delivered(*sample, who=h, corner_bundle=True)[-1]
        for h in (0, len(sample[0]["faces"]) - 1)
    ]


def settings(panel):
    return [dict(level=l, seed=s) for l, s in PANELS[panel]]


if __name__ == "__main__":
    release(Path(sys.argv[2]), Path(sys.argv[3]), LAW, settings(sys.argv[1]), trial)
