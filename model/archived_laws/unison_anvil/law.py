"""Weighing charges with a finite instrument that takes the recoil at a crossing."""

import math
from functools import partial
from pathlib import Path
import sys
import numpy as np
from ..unison.candidate import appointments
from ..unison_tally.meters import require
from ..unison_aperture import law as base
from ..unison_return_field.wave import digit
from ..unison_return_field.replay import release
from ..unison_rail import law as rail
from .collision import axis, scatter, audit, exchange

LAWS = {
    "isolated": "Unison Anvil",
    "linked": "Unison Anvil linked",
    "release": "Unison Anvil release",
}
COLUMNS = {"isolated": 7, "linked": 9, "release": 12}


def width(mode):
    return rail.WIDTH + 3 * COLUMNS[mode] + 2


PANELS = {
    "pilot": [(1, 63192), (2, 97193)],
    "test": [(2, k) for k in (99193, 100193, 101193)],
}


def settings(panel):
    return [
        dict(level=l, seed=s, arm=a)
        for l, s in PANELS[panel]
        for a in ("three", "flat")
    ]


class Field(rail.Field):
    def __init__(self, info, name, arm, check, ends, *, mode):
        self.mode = mode
        self.width = width(mode)
        super().__init__(info, name, "axial", check, ends)
        n = len(self.home)
        self.body = np.zeros((n, 3))
        self.stock = np.zeros(n)
        self.absorbed = np.zeros(n)
        self.mass2 = np.ones(n)
        self.axes = axis(arm)
        a, b = base.split(self.step)
        self.m = 2 * math.sqrt(a * b)
        self.service = [
            (i, j, self.home[i].index(j), self.home[j].index(i))
            for i, j in appointments(info)[1]
        ]

    def run(self, flux, background):
        self.obs = np.zeros((len(self.home), 3, COLUMNS[self.mode]))
        if self.mode == "isolated":
            return super().run(flux, background)
        for i, j, x, y in self.service:
            h, w = exchange(
                self.body[i],
                self.body[j],
                self.mass2[i],
                self.mass2[j],
                self.axes[x],
                self.axes[y],
                self.check,
            )
            self.obs[i, x, 7:9] = h, w
            self.obs[j, y, 7:9] = h, -w
        if self.mode == "linked":
            return super().run(flux, background)
        current = self.absorbed.copy()
        changed = super().run(flux, background)
        self.emit((self.absorbed == current) & (current > 0))
        return changed

    def emit(self, can):
        # Release only on a later pass with no new capture at this home.
        # Each end can make a proposal into a previously clear channel.
        busy = {self.ind[p[0], p[1]][0] for p in self.group}
        for j in np.flatnonzero(can):
            n = int(self.absorbed[j])
            q = 1 if self.stock[j] > 0 else -1
            require(n >= 1 and abs(self.stock[j] - q) <= n - 1, "stock")
            Q = self.body[j]
            m = self.m
            E = (1 + (n - 1) * m) ** 2
            S = math.sqrt(self.mass2[j] + Q @ Q)
            if self.mass2[j] <= (1 + n * m) ** 2:
                continue
            for dest in sorted(self.home[j], key=lambda k: -self.route(j, k, q)):
                if self.ind[j, dest][0] in busy:
                    continue
                k = self.home[j].index(dest)
                v = self.axes[k]
                t = scatter(Q, S, m, E, v)
                if self.check:
                    audit(Q, S, m, E, v, t)
                if t is None:
                    continue
                energy = math.hypot(m, t)
                self.body[j] = Q - t * v
                require(
                    abs(energy + math.sqrt(E + self.body[j] @ self.body[j]) - S) < 1e-8,
                    "release",
                )
                self.mass2[j] = E
                self.absorbed[j] -= 1
                self.stock[j] -= q
                self.obs[j, k, 9:12] = q, t, energy
                f = (energy + t) / 2
                A = np.diag(np.sqrt([f, m * m / (4 * f)])).astype(complex)
                self.group.append((int(j), dest, 0.0, q, A, 1.0 + 0j))
                break

    def transport(self):
        all_signals = super().transport()
        self.watches_on_signals = [
            z
            for p, z in zip(all_signals, self.watches_on_signals, strict=True)
            if p is not None
        ]
        return [p for p in all_signals if p is not None]

    def record(self, e):
        # Include the bound charge in the divergence check while keeping
        # its separate meter out of the mobile pressure brake.
        self.ternary += self.stock
        lab = super().record(e)
        self.ternary -= self.stock
        self.rows[-1] = np.column_stack(
            (
                lab,
                digit(
                    np.column_stack(
                        (
                            self.obs.reshape(len(self.home), -1),
                            self.absorbed,
                            self.stock,
                        )
                    )
                ),
            )
        )
        return self.rows[-1]

    def crossing(self, i, j, dest, q, a, b):
        x, y = map(self.home[j].index, (i, dest))
        u, v = self.axes[x], self.axes[y]
        p = a - b
        m = 2 * math.sqrt(a * b)
        old = self.body[j]
        Q = old - p * u
        E = self.mass2[j]
        S = math.sqrt(E + old @ old) + a + b
        self.obs[j, y, 6] += 1
        t = scatter(Q, S, m, E, v)
        if self.check:
            audit(Q, S, m, E, v, t)
        self.obs[j, x, 0:2] += p, a + b
        if t is None:
            self.mass2[j] = S * S - Q @ Q
            require(self.mass2[j] >= E + m * m - 1e-8, "combined timelike")
            self.body[j] = Q
            self.stock[j] += q
            self.absorbed[j] += 1
            self.obs[j, x, 5] += 1
            return
        self.body[j] = Q - t * v
        energy = math.hypot(m, t)
        require(
            abs(energy + math.sqrt(E + self.body[j] @ self.body[j]) - S) < 1e-8,
            "two-body work",
        )
        self.obs[j, y, 2:5] += t, energy, 1
        f = (energy + t) / 2
        return f, a * b / f


def trial(name, level, seed, arm, service=None, reverse=False, *, mode):
    return base.trial(
        name, level, seed, arm, service, reverse, apparatus=partial(Field, mode=mode)
    )


if __name__ == "__main__":
    root, ld = map(Path, sys.argv[1:3])
    mode = sys.argv[3]
    dest = root / mode
    dest.mkdir(exist_ok=True, parents=True)
    for panel in sys.argv[4:] or PANELS:
        release(
            dest / panel, ld, LAWS[mode], settings(panel), partial(trial, mode=mode)
        )
