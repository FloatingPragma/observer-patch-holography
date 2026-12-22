"""An experimental charged wave with reciprocal motion on each live link."""

import numpy as np
from pathlib import Path
import sys
from model.candidate_laws.unison_tally.meters import Watches, require
from model.candidate_laws.unison_loom import law as loom
from model.candidate_laws.unison_loom.connection import Mesh, central
from model.candidate_laws.unison_spindle.law import Spindle
from model.candidate_laws.unison import versions
from ..replay import release

from ..wave import clock, digit

LAW = "Charged return field"

PANELS = {
    "pilot": [(0, 60191), (0, 61191), (1, 63192)],
    "live": [(l, k + 1 + l) for l in (1, 2) for k in (66190, 67190, 68190)],
}
ARMS = ("linked", "mute", "absolute")
WIDTH = 22


def power(x):
    return abs(x) ** 2 / 5


def det(u):
    v = np.linalg.det(u[:, :3, :3])
    require(np.max(abs(abs(v) - 1)) < 1e-8, "determinant")
    return v / abs(v)


class Charge:
    def __init__(self, info, name, arm, check, ends):
        self.home = info["neighbors"]
        n = len(self.home)
        self.watches = Watches(info, 1, check, WIDTH)
        self.reversed = check
        self.left, self.right = ends.T
        self.a = np.array([self.home[i].index(j) for i, j in ends])
        self.b = np.array([self.home[j].index(i) for i, j in ends])
        self.factor = clock(name)[0]
        self.arm = arm
        initial = np.array(info["initial_loads"], float) - 1
        self.counter = initial**2
        if arm == "absolute":
            initial = abs(initial)
        self.psi = np.tile(initial[:, None], (1, 5)).astype(complex)
        self.rows = []
        self.charge = np.zeros(n)

    def orient(self, z):
        out = np.empty_like(self.psi[:, :3])
        out[self.left, self.a] = z.conj()
        out[self.right, self.b] = z
        return out

    def move(self, u, flux):
        self.z = det(u)
        self.before = power(self.psi).sum(axis=1)
        self.sent = 2 * self.psi.mean(axis=1, keepdims=True) - self.psi
        i, j, a, b = self.left, self.right, self.a, self.b
        x = self.sent
        kick = power(x[j, b]) - power(x[i, a])
        pos = x[j, b] * self.z.conj()
        neg = x[i, a] * self.z
        if self.reversed:
            for k in reversed(range(len(i))):
                self.psi[j[k], b[k]] = neg[k]
                self.psi[i[k], a[k]] = pos[k]
        else:
            self.psi[i, a] = pos
            self.psi[j, b] = neg
        self.psi[:, 3] = self.factor * x[:, 4]
        self.psi[:, 4] = self.factor.conjugate() * x[:, 3]
        self.after = power(self.psi).sum(axis=1)
        self.charge += np.bincount(i, flux, minlength=len(self.psi)) - np.bincount(
            j, flux, minlength=len(self.psi)
        )
        change = np.bincount(i, kick, minlength=len(self.psi)) - np.bincount(
            j, kick, minlength=len(self.psi)
        )
        require(
            np.max(abs(self.after - self.before - change)) < 1e-9, "local continuity"
        )
        return flux if self.arm == "mute" else flux + kick

    def record(self, u, e):
        lab, display = self.watches.calibrate()
        i, j = self.left, self.right
        electric = central(e)
        div = np.bincount(i, electric, minlength=len(lab)) - np.bincount(
            j, electric, minlength=len(lab)
        )
        pred = self.charge.copy()
        if self.arm != "mute":
            pred += self.after - self.counter
        require(np.max(abs(div - pred)) < 1e-7, "Gauss")
        if self.watches.index >= 2:
            # One close mean, outgoing comparisons on all three ports,
            # phase of each transport before and after the electric change.
            read = np.column_stack(
                [
                    self.psi.mean(axis=1),
                    self.sent[:, :3],
                    self.orient(self.z),
                    self.orient(det(u)),
                ]
            )
            lab[:, -WIDTH] = display[0]
            lab[:, -WIDTH + 1 :] = digit(
                np.column_stack([self.after, read.real, read.imag])
            )
        self.rows.append(lab)
        return lab


def trial(name, level, seed, arm, service=None, reverse=False):
    base, stream = {"spindle": (Spindle, 638), "loom": (loom.Loom, 637)}[name]
    store = {}

    class Local(Mesh):
        def __init__(self, info):
            super().__init__(info)
            store["field"] = Charge(info, name, arm, reverse, self.ends)

        def step(self, u, e, flux, gradient=None):
            mem = store["field"]
            z = mem.move(u, flux)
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
        else np.zeros((0, n, 4 + n + WIDTH), dtype="<i4")
    )
    versions.audit(*sample)
    return sample


def settings(panel):
    return [dict(level=l, seed=s, arm=a) for l, s in PANELS[panel] for a in ARMS]


if __name__ == "__main__":
    release(Path(sys.argv[2]), Path(sys.argv[3]), LAW, settings(sys.argv[1]), trial)
