"""Two counterflows exchange real work with the central electric meter."""

from pathlib import Path
import numpy as np
import sys
from ..unison_tally.meters import Watches, require
from ..unison_return_field.wave import clock, digit
from ..unison_return_field.replay import release
from ..unison_loom.connection import Mesh, H, central
from ..unison_loom import law as loom
from ..unison_spindle.law import Spindle
from ..unison import versions
from . import gate

WIDTH = 25
LAW = "Reciprocal gain and two flows"
PANELS = {
    "pilot": [(0, 60191), (1, 63192)],
    "live": [(2, 81193), (2, 93193)],
    "new": [(1, 94192), (2, 95193)],
    "more": [(2, s) for s in (96193, 97193, 98193)],
    "challenge": [(1, 63192), (2, 97193), (2, 99193), (2, 100193), (2, 101193)],
}
ARMS = {
    "rest": (0, 0),
    "right": (1, 0),
    "left": (-1, 0),
    "charged": (0, 1),
    "reverse": (0, -1),
    "fast": (1, 1),
    "second": (2, 0),
    "opposite": (-2, 0),
    "driven": (2, 1),
}


def settings(panel):
    tests = []
    for level, seed in PANELS[panel]:
        if panel == "challenge":
            arms = ["second", "opposite", "driven"]
            if seed >= 99193:
                arms.extend(("charged", "reverse"))
        else:
            arms = ["rest", "right", "left", "charged", "reverse", "fast"]
        tests.extend(dict(level=level, seed=seed, arm=a) for a in arms)
    return tests


def launch(name, mode):
    # A balanced splitter with the other input given a quarter turn.
    c = clock(name)[0] * 1j
    bright = abs(1 + c) ** 2 / 4
    dark = abs(1 - c) ** 2 / 4
    # Second stage. The two unused beams return to the source.
    if mode == 0:
        return bright * dark, dark * bright
    if abs(mode) == 2:
        # Half of the bright output, and both unlike outcomes of
        # two more splits of the dark output. Hold their product fixed.
        pair = (bright / 2, 2 * bright * dark**2)
        return pair if mode == 2 else pair[::-1]
    if mode > 0:
        return bright**2, dark**2
    return dark**2, bright**2


class Gate:
    def __init__(self, info, name, arm, check, ends):
        self.home = info["neighbors"]
        self.i, self.j = ends.T
        self.ind = {(int(i), int(j)): (k, 1) for k, (i, j) in enumerate(ends)}
        self.ind.update({(int(j), int(i)): (k, -1) for k, (i, j) in enumerate(ends)})
        self.port = np.array([self.home[i].index(j) for i, j in ends])
        self.back = np.array([self.home[j].index(i) for i, j in ends])
        self.check = check
        self.width = WIDTH
        self.watches = Watches(info, 1, check, WIDTH)
        self.rows = []
        self.first = 0
        self.last = self.home[0][0]
        self.chirality = 1
        self.x = 0.5
        mode, self.q = ARMS[arm]
        self.a, self.b = launch(name, mode)
        self.initial = (self.a, self.b)
        self.reference = self.distribution()
        self.angle = 1.0 + 0j
        self.ternary = np.zeros(len(self.home))

    def distribution(self):
        y = np.zeros(len(self.home))
        y[self.first] = 1 - self.x
        y[self.last] = self.x
        return y

    def cross(self):
        i, j = self.first, self.last
        if self.x == 1.0:
            self.first = j
            self.last = self.home[j][(self.home[j].index(i) + self.chirality) % 3]
            self.x = 0.0
        else:
            require(self.x == 0.0, "end")
            self.last = i
            self.first = self.home[i][(self.home[i].index(j) + self.chirality) % 3]
            self.x = 1.0
        self.chirality *= -1

    def div(self, x):
        return np.bincount(self.i, x, minlength=len(self.home)) - np.bincount(
            self.j, x, minlength=len(self.home)
        )

    def move(self, u, flux, bare):
        initial = self.distribution()
        self.bare = bare
        after = bare.copy()
        self.duration = np.zeros_like(bare)
        self.meetings = np.zeros_like(bare)
        self.current = np.zeros_like(bare)
        self.breaks = np.zeros_like(bare)
        left = 1.0
        for _ in range(80):
            if left < 1.0e-12:
                break
            edge, sign = self.ind[self.first, self.last]
            g = sign * after[edge]
            a, b = self.a, self.b
            args = a, b, self.x, g, self.q, left
            result = gate.first(*args)
            if self.check:
                gate.audit(*args, result)
            kind, t, amount, f, h = result
            require(0 < t <= left + 1.0e-8 and abs(amount) <= t + 1.0e-10, "budget")
            # Remaining flow is the two-way service charge on that contact.
            forward = (t + amount) * 0.5
            back = (t - amount) * 0.5
            paid = self.q * (g - self.q * amount / 2)
            require(
                abs(f - a - forward * paid) < 1.0e-8
                and abs(h - b + back * paid) < 1.0e-8,
                "arm work",
            )
            require(abs(a * b - f * h) < 1.0e-8, "visibility")
            self.duration[edge] += t
            self.current[edge] += sign * amount
            self.breaks[edge] += 1
            self.meetings[edge] += 2 * (a * back + b * forward)
            self.a, self.b = f, h
            left -= t
            self.x += amount
            after[edge] -= self.q * sign * amount
            if kind == "end":
                self.x = float(self.x > 0.5)
                self.cross()
        else:
            raise ValueError("chatter")
        self.angle *= np.exp(-1.0j * self.meetings.sum())
        self.ternary += self.div(flux)
        require(
            np.max(abs(self.distribution() - initial + self.div(self.current)))
            < 1.0e-8,
            "local",
        )
        return flux - self.q * self.current

    def orient(self, voltage, sign=-1):
        a = np.zeros((len(self.home), 3))
        a[self.i, self.port] = voltage
        a[self.j, self.back] = sign * voltage
        return a

    def record(self, u, e):
        lab, display = self.watches.calibrate()
        if self.watches.index >= 2:
            lab[:, -WIDTH] = display[0]
        voltage = central(e)
        y = self.distribution()
        require(
            np.max(
                abs(self.div(voltage) - self.ternary - self.q * (y - self.reference))
            )
            < 1.0e-7,
            "charge",
        )
        source = self.reference if self.watches.index == 1 else np.zeros_like(y)
        # Six home meters and six per contact, with both ends recorded.
        bank = [
            y,
            self.a * y,
            self.b * y,
            self.angle.real * y,
            self.angle.imag * y,
            source,
            self.orient(self.duration, 1),
            self.orient(self.current),
            self.orient(self.bare),
            self.orient(voltage),
            self.orient(self.meetings, 1),
            self.orient(self.breaks, 1),
        ]
        lab[:, -24:] = digit(np.column_stack(bank))
        self.rows.append(lab)
        return lab


def trial(name, level, seed, arm, service=None, reverse=False):
    require(arm in ARMS, "arm")
    base, stream = {"spindle": (Spindle, 638), "loom": (loom.Loom, 637)}[name]
    store = {}

    class Local(Mesh):
        def __init__(self, info):
            super().__init__(info)
            store["field"] = Gate(info, name, arm, reverse, self.ends)

        def step(self, u, e, flux, gradient=None):
            mem = store["field"]
            bare = central(e) + flux - H * central(gradient)
            z = mem.move(u, flux, bare)
            new = super().step(u, e, z, gradient)
            store["journal"] = mem.record(*new)
            return new

    class Record(base):
        def repair(self, codes, lo, hi, rate, close, flag):
            super().repair(codes, lo, hi, rate, close, flag, store.pop("journal"))

    sample = loom.simulate(
        level,
        seed,
        exchange=Record,
        hand_stream=stream,
        mesh_type=Local,
        collider=service,
    )
    field = store["field"]
    n = len(field.home)
    sample[1]["lab"] = (
        np.stack(field.rows)
        if field.rows
        else np.zeros((0, n, 4 + n + field.width), dtype="<i4")
    )
    versions.audit(*sample)
    return sample


if __name__ == "__main__":
    root, ld = map(Path, sys.argv[1:3])
    root.mkdir(exist_ok=True, parents=True)
    for panel in sys.argv[3:] or PANELS:
        release(root / panel, ld, LAW, settings(panel), trial)
