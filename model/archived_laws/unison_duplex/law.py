"""A center and a return at each port, with electric exchange on mutual consent."""

from pathlib import Path
import numpy as np
import sys
from ..unison_tally.meters import Watches, require
from ..unison_return_field.wave import clock, digit
from ..unison_return_field.current.charge import det
from ..unison_return_field.replay import release
from ..unison_loom.connection import Mesh, H, central
from ..unison_loom import law as loom
from ..unison_spindle.law import Spindle
from ..unison import versions

WIDTH = 26
LAW = "Unison Duplex, separate emissions and returns"
PANELS = {"both": [(1, 63192), (2, 81193)], "again": [(1, 92192), (2, 93193)]}
ARMS = ("ordinary", "held", "single")


def settings(panel):
    return [dict(level=l, seed=s, arm=a) for l, s in PANELS[panel] for a in ARMS]


def opening(info, arm):
    if arm == "single":
        y = np.zeros(len(info["neighbors"]))
        y[0] = 1.0
        return y
    return np.array(info["initial_loads"], float) - 1.0


class Gate:
    def __init__(self, info, name, arm, check, ends):
        self.home = info["neighbors"]
        self.near = np.array(self.home)
        self.back = np.array(
            [[self.home[j].index(i) for j in row] for i, row in enumerate(self.home)]
        )
        self.i, self.j = ends.T
        self.a = np.array([self.home[i].index(j) for i, j in ends])
        self.b = np.array([self.home[j].index(i) for i, j in ends])
        self.check = check
        self.held = arm == "held"
        self.turn = clock(name)[0]
        self.watches = Watches(info, 1, check, WIDTH)
        self.width = WIDTH
        self.rows = []
        y = opening(info, arm)
        self.w = np.repeat(y[:, None], 3, axis=1).astype(complex)
        self.echo = np.zeros_like(self.w)
        self.initial = y
        self.counter = y**2
        self.stock = np.zeros(len(y))

    def div(self, x):
        return np.bincount(self.i, x, minlength=len(self.home)) - np.bincount(
            self.j, x, minlength=len(self.home)
        )

    def orient(self, z):
        out = np.zeros(self.near.shape, z.dtype)
        out[self.i, self.a] = z.conj() if np.iscomplexobj(z) else z
        out[self.j, self.b] = z if np.iscomplexobj(z) else -z
        return out

    def move(self, u, flux, bare):
        self.z = z = self.orient(det(u))
        prev = self.w
        n = self.turn.real
        h = 1.0j * self.turn.imag
        peer = (self.near, self.back)
        q = (abs(prev) ** 2).sum(1) / 3.0
        returns = self.echo
        owned = q + (abs(returns[peer]) ** 2).sum(1) / 3.0
        # Read the available gain at each home before applying the wave kick.
        self.gain = gain = self.orient(digit(bare))
        contrast = digit(q)[:, None].astype(np.int64) - digit(q)[self.near]
        require(np.max(abs(contrast)) <= 1000001, "power contrast")
        score = contrast * (2 * gain.astype(np.int64) - contrast)
        score = np.where((abs(contrast) > 500000) & (score > 0), score, 0)
        # A returning signal already occupies its center at the time of a zero.
        vacant = digit(owned) == 0
        score = np.where(vacant[:, None] | vacant[self.near], score, 0)
        if self.held:
            score[:] = 0
        top = score.max(1, keepdims=True)
        picked = (score == top) & (score > 0)
        picked &= picked.sum(1, keepdims=True) == 1
        moves = picked & picked[peer]
        busy = moves.any(1)
        if self.check:
            # Scalar independent evaluation in reverse link order.
            for i, j, a, b in zip(
                self.i[::-1], self.j[::-1], self.a[::-1], self.b[::-1]
            ):
                test = (
                    score[i, a] > 0
                    and all(score[i, a] > score[i, k] for k in range(3) if k != a)
                    and all(score[j, b] > score[j, k] for k in range(3) if k != b)
                )
                require(moves[i, a] == test, "mutual")
        # Each receiver has one returning entry per interface as well as a sender.
        x = n * z * returns[peer] + h * prev
        y = n * z * prev[peer] + h * returns
        if self.check:
            sigma = np.empty_like(x)
            reply = np.empty_like(y)
            for k in reversed(range(3)):
                for i in reversed(range(len(x))):
                    j = self.near[i, k]
                    a = self.back[i, k]
                    r = np.array([[h, n * z[i, k]], [n * z[j, a], h]]) @ np.array(
                        [prev[i, k], returns[j, a]]
                    )
                    sigma[i, k], reply[j, a] = r
            require(
                max(np.max(abs(x - sigma)), np.max(abs(y - reply))) < 1.0e-10,
                "edge check",
            )
        y[busy[self.near]] = returns[busy[self.near]]
        change = (abs(y) ** 2 - abs(returns) ** 2) / 3.0
        kick = change - change[peer]
        at, port = np.where(moves)
        to = self.near[at, port]
        x[at] = prev[to] * z[at, port, None]
        kick[at, port] += q[to] - q[at]
        self.w = x
        self.echo = y
        self.kick = kick
        require(np.max(abs(kick + kick[peer])) < 1.0e-10, "opposite")
        require(
            np.max(abs(kick.sum(1) + q - (abs(x) ** 2).sum(1) / 3.0 - change.sum(1)))
            < 1.0e-10,
            "balance",
        )
        self.stock += self.div(flux)
        return flux + kick[self.i, self.a]

    def record(self, u, e):
        rho = self.orient(det(u))
        self.echo *= rho * self.z.conj()
        lab, display = self.watches.calibrate()
        q = ((abs(self.w) ** 2 + abs(self.echo) ** 2).sum(1)) / 3.0
        electric = central(e)
        require(
            np.max(abs(self.div(electric) - self.stock - q + self.counter)) < 1.0e-7,
            "Gauss",
        )
        # No direction-resolved signal bank, no swap flag and no identity number.
        phase = (self.w + self.echo).mean(1)
        if self.watches.index >= 2:
            lab[:, -WIDTH] = display[0]
        lab[:, -25:-22] = self.gain
        initial = self.initial if self.watches.index == 1 else np.zeros_like(q)
        bank = [
            q,
            phase.real,
            phase.imag,
            self.z.real,
            self.z.imag,
            self.kick,
            self.orient(electric),
            initial,
            rho.real,
            rho.imag,
        ]
        lab[:, -22:] = digit(np.column_stack(bank))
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
