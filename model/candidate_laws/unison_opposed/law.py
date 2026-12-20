"""Two locally compared port triplets, each moving on the other's inverse."""

from pathlib import Path
import sys
from functools import partial
import numpy as np
from ..unison_tally.meters import Watches, require
from ..unison_return_field.wave import clock, digit
from ..unison_return_field.current.charge import det
from ..unison_return_field.replay import release
from ..unison_loom import law as loom
from ..unison_loom.connection import Mesh, central
from ..unison_spindle.law import Spindle
from ..unison import versions


def levels(*base):
    return [(level, seed + 1 + level) for level in (1, 2) for seed in base]


PANELS = {
    "pilot": [(0, 60191), (0, 61191), (1, 63192)],
    "live": levels(71190, 72190),
    "pulse": levels(73190, 74190, 75190),
    "paired": levels(76190, 77190),
    "ordinary": levels(76190, 77190),
    "area": levels(78190, 79190),
}
TITLES = {
    "pilot": "Opposed triplets",
    "live": "Opposed triplets",
    "pulse": "Opposed triplets, single release",
    "ordinary": "Opposed triplets, ordinary control",
    "paired": "Opposed triplets, contact fringes",
    "area": "Opposed triplets, contact and input determinant",
}
ETA = 1 / 64


def width(panel, arm):
    if panel == "area":
        return 28
    if panel == "paired":
        return 25
    return 26 + 48 * (arm == "free")


def compare(x):
    return 2 * x.mean(axis=1, keepdims=True) - x


class Pair:
    def __init__(self, info, name, arm, check, ends, panel):
        self.home = info["neighbors"]
        n = len(self.home)
        self.panel = panel
        self.width = width(panel, arm)
        self.watches = Watches(info, 1, check, self.width)
        self.check = check
        self.left, self.right = ends.T
        self.a = np.array([self.home[i].index(j) for i, j in ends])
        self.b = np.array([self.home[j].index(i) for i, j in ends])
        self.here = np.arange(n)
        self.near = np.array(self.home)
        self.back = np.array(
            [[self.home[j].index(i) for j in row] for i, row in enumerate(self.home)]
        )
        self.arm = "linked" if arm in ("opening", "single") else arm
        initial = np.array(info["initial_loads"], float) - 1
        if panel == "pulse" or arm == "single":
            initial = (self.here == 0).astype(float)
        self.counter = initial**2
        if arm == "free":
            self.turn = clock(name)[[0, 0, 0, 1, 2]]
            self.probe = np.array([0, ETA, -ETA, 0, 0])
        else:
            self.turn = clock(name)[:1]
            self.probe = np.zeros(1)
        self.r = np.tile(initial[:, None, None], (1, 3, len(self.turn))).astype(complex)
        self.l = np.zeros_like(self.r)
        self.charge = np.zeros(n)
        self.rows = []

    def orient(self, z):
        x = np.empty(self.near.shape, complex)
        x[self.left, self.a] = z.conj()
        x[self.right, self.b] = z
        return x

    def contact(self, sent, old, rt, lt):
        peer = self.near, self.back

        # At each home compare the local entrance to its own exit.
        def fringe(v, x):
            def balanced(a, b):
                return (abs(a + b) ** 2 - abs(a - b) ** 2) / 4

            z = balanced(v, x) + 1j * balanced(v, -1j * x)
            require(np.max(abs(z - v.conj() * x)) < 1e-11, "quarter-turn detector")
            return z[:, :, 0]

        self.a_read = fringe(old, rt)
        self.b_read = fringe(sent, lt)
        if self.panel == "area":
            # A local antisymmetric comparison in a common link frame.
            # The link phase multiplies both columns at one end and cancels.
            aa = sent[:, :, 0]
            bb = old[:, :, 0]
            self.area = abs(aa * aa[peer] - bb * bb[peer])
            if self.check:
                p = np.stack([aa, bb], axis=-1)
                q = np.stack([bb[peer], aa[peer]], axis=-1)
                s = np.stack([p, q], axis=-2)
                require(
                    np.max(abs(self.area - abs(np.linalg.det(s)))) < 1e-10, "input area"
                )
        self.powers = [abs(x[:, :, 0]) ** 2 for x in (sent, old, rt, lt)]

    def move(self, u, flux):
        self.before = self.orient(det(u))
        links = self.before if self.arm != "free" else np.ones_like(self.before)
        # Each pair has one right input here and one left input across
        # this link. Each home handles three pairs of each orientation.
        old = self.l
        sent = compare(self.r)
        scale = self.turn.real
        reflect = 1j * self.turn.imag
        peer = self.near, self.back

        def incoming(x):
            if self.check:
                out = np.empty_like(x)
                for i, j, a, b in zip(
                    self.left[::-1], self.right[::-1], self.a[::-1], self.b[::-1]
                ):
                    out[i, a] = x[j, b]
                    out[j, b] = x[i, a]
                return out
            return x[peer]

        rt = scale * (links[:, :, None] * incoming(sent)) + reflect * old
        lt = scale * (links[:, :, None] * incoming(old)) + reflect * sent
        if self.check:
            c = 2 * np.ones((3, 3)) / 3 - np.eye(3)
            sc = links[:, :, None] * (c @ self.r)[peer]
            cs = c @ (links[:, :, None] * old[peer])
            require(np.max(abs(rt - scale * sc - reflect * self.l)) < 1e-11, "right")
            require(
                np.max(abs(compare(lt) - scale * cs - reflect * self.r)) < 1e-11, "left"
            )
        # Power lost by the opposite entrance for each rightward link.
        flow = (abs(rt[:, :, 0]) ** 2 - abs(old[:, :, 0]) ** 2) / 3
        i, j, a, b = self.left, self.right, self.a, self.b
        kick = flow[i, a] - flow[j, b]
        total = lambda r, l: ((abs(r) ** 2 + abs(l) ** 2) / 3).sum(1)
        before = total(self.r, old)
        if self.panel in ("paired", "area"):
            self.contact(sent, old, rt, lt)
        self.r, self.l = rt, compare(lt)
        if self.arm == "free":
            x, y = np.cos(self.probe), -1j * np.sin(self.probe)
            self.r, self.l = x * self.r + y * self.l, x * self.l + y * self.r
        after = total(self.r, self.l)
        require(np.max(abs(after.sum(0) - self.counter.sum())) < 1e-8, "norm")
        self.after = after[:, 0]

        def div(f):
            return np.bincount(i, f, minlength=len(self.home)) - np.bincount(
                j, f, minlength=len(self.home)
            )

        self.charge += div(flux)
        require(
            np.max(abs(self.after - before[:, 0] - div(kick))) < 1e-10, "continuity"
        )
        return flux + kick if self.arm == "linked" else flux

    def check_charge(self, e):
        i, j = self.left, self.right
        electric = central(e)
        div = np.bincount(i, electric, minlength=len(self.home)) - np.bincount(
            j, electric, minlength=len(self.home)
        )
        pred = self.charge.copy()
        if self.arm == "linked":
            pred += self.after - self.counter
        require(np.max(abs(div - pred)) < 1e-7, "Gauss")

    def record(self, u, e):
        lab, display = self.watches.calibrate()
        self.check_charge(e)
        if self.watches.index >= 2:
            if self.panel in ("paired", "area"):
                A, B = self.a_read, self.b_read
                extra = [self.area] if self.panel == "area" else []
                bank = [A.real, A.imag, B.real, B.imag, *extra, *self.powers]
            else:

                def flatten(a):
                    return a.transpose(0, 2, 1).reshape(len(lab), -1)

                word = np.column_stack(
                    [self.before, self.orient(det(u)), flatten(self.r), flatten(self.l)]
                )
                bank = [self.after, word.real, word.imag]
            lab[:, -self.width] = display[0]
            lab[:, -self.width + 1 :] = digit(np.column_stack(bank))
        self.rows.append(lab)
        return lab


def trial(name, level, seed, arm, service=None, reverse=False, *, panel):
    require(arm in arms(panel), "arm")
    return simulate(
        name,
        level,
        seed,
        service,
        partial(Pair, name=name, arm=arm, check=reverse, panel=panel),
    )


def simulate(name, level, seed, service, instrument):
    base, stream = {"spindle": (Spindle, 638), "loom": (loom.Loom, 637)}[name]
    store = {}

    class Local(Mesh):
        def __init__(self, info):
            super().__init__(info)
            store["field"] = instrument(info, ends=self.ends)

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
        else np.zeros((0, n, 4 + n + field.width), dtype="<i4")
    )
    versions.audit(*sample)
    return sample


def arms(panel):
    if panel not in PANELS:
        raise ValueError(panel)
    if panel in ("paired", "area", "ordinary"):
        return ("opening", "single")
    return ("linked", "mute", "free")


def settings(panel):
    return [
        dict(level=level, seed=s, arm=a)
        for level, s in PANELS[panel]
        for a in arms(panel)
    ]


if __name__ == "__main__":
    root, ldc = map(Path, sys.argv[1:3])
    root.mkdir(exist_ok=True, parents=True)
    for panel in sys.argv[3:] or PANELS:
        release(
            root / panel,
            ldc,
            TITLES[panel],
            settings(panel),
            partial(trial, panel=panel),
        )
