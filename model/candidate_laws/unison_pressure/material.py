"""Unison Pressure. One measured field comparison at each completed flight."""

import numpy as np
from ..unison_tally.material import Meter
from ..unison_tally.meters import MARK, FULL, BIRTH, Watches, require
from ..chime import sphere
from ..unison.candidate import appointments
from ..unison_strip_relay.stages import local_cost

EXIT, BEFORE, AFTER, IMPULSE, REFUND = range(7, 12)
WIDTH = 12


def transfer(a, b, bank, reverse=False):
    # Independent service enumerates outgoing rows in decreasing order.
    if reverse:
        for keep in range(b - 1, 0, -1):
            u, v = divmod(a * b, keep)
            if not v:
                return (u - a, b - keep) if u + keep <= a + b + bank else (0, 0)
    else:
        for extra in range(1, bank + b):
            rows, left = divmod(a * b, a + extra)
            if not left:
                return (extra, b - rows) if extra + rows <= bank + b else (0, 0)
    return 0, 0


class Carrier(Meter):
    def forward(self, events, marks):
        src, x, mark = self.track.move()
        self.x = x
        target = events[x]
        target[MARK] = marks[x]
        target[1 + self.adj[x].index(src)] += 1
        if mark:
            target[mark] += 1
        return src, x, mark

    def change(self, src, row, bank, drive, active):
        step = self.track
        x = self.x
        adj = self.adj[x]
        if self.reverse:
            shift = self.words[0] - self.words[1]
            step.t = 0
            offset = shift % len(step.path)
            step.path = step.path[offset:] + step.path[:offset]
            plus, minus = step.path[1], step.path[-1]
        else:
            plus = adj[step.exit]
            minus = adj[(step.exit + step.sense) % 3]
        require(plus == src and plus != minus, "orientation")
        # Quiet coincidence. Both carriers leave without a transaction.
        if row[1:4].sum() != 1:
            return
        row[EXIT] = 1 + adj.index(minus)
        row[BEFORE] = bank[x]
        delta = drive[x, adj.index(plus)] - drive[x, adj.index(minus)]
        require(delta != 0, "tie")
        s = 1 if delta > 0 else -1
        self.side = int(s < 0)
        a, b = self.words[::s]
        f, g = transfer(a, b, bank[x], self.reverse) if active else (0, 0)
        if f:
            self.count += 1
            require(self.fire(f) == g, "different transfer")
            row[IMPULSE] = s * f
            row[REFUND] = g
            bank[x] += g - f
        row[AFTER] = bank[x]
        require(
            bank[x] >= 0 and self.original == self.words[0] * self.words[1],
            "local balance",
        )
        if self.reverse:
            step.a, step.b = self.words
        else:
            step.word = tuple(self.words)


class Memory:
    def __init__(self, info, reverse, active, instrument=None):
        self.width = WIDTH if instrument is None else instrument.width
        self.launch = Carrier if instrument is None else instrument.launch
        self.active = active
        self.drive = None
        self.n = len(info["neighbors"])
        self.steps = local_cost(info)
        self.geometry = info["neighbors"]
        v, order, idx, _, _ = appointments(info)
        self.endpoints = np.array(order)[np.argsort(idx)]
        self.layers = sphere._layers(order, v, reverse)
        self.location = {tuple(p): i for i, p in enumerate(self.endpoints)}
        self.rows = []
        self.packets = []
        self.check = reverse
        self.age = np.array([int(a != 1) for a in info["initial_loads"]])
        self.watches = Watches(info, self.steps, reverse, self.width)
        self.minus = np.zeros(self.n, int)
        self.ordinary = np.array(info["initial_loads"], int)
        self.charge = self.ordinary.copy()
        self.bank = 3 - self.age
        self.initial = self.ordinary.copy()
        self.slots = np.array(
            [
                [self.location[min(i, j), max(i, j)] for j in v]
                for i, v in enumerate(self.geometry)
            ]
        )
        self.gains = np.where(
            np.array(self.geometry) > np.arange(self.n)[:, None], 1, -1
        )

    def closing(self, close):
        self.drive = close[self.slots] * self.gains

    def ballot(self, codes, reserve):
        launches = []
        for ids, ii, jj, ls, rs in self.layers:
            for i, j, x, y in zip(ii, jj, ls, rs):
                z = int(codes[i, x])
                before, after = divmod(z, 9)
                p, q = divmod(before, 3)
                f, g = divmod(after, 3)
                require(self.ordinary[i] == p and self.ordinary[j] == q, "opening")
                require(
                    bool(self.age[i]) == (p != 1) and bool(self.age[j]) == (q != 1),
                    "word",
                )
                self.ordinary[i], self.ordinary[j] = f, g
                if p == q and p != 1:
                    reserve[i] += self.age[i] - 1
                    reserve[j] += self.age[j] - 1
                    self.age[i] = self.age[j] = 1
                elif p == f:
                    continue
                elif p + q == 2:
                    home, peer = (i, j) if p == 2 else (j, i)
                    a, b = self.age[home], self.age[peer]
                    launches.append((home, peer, a, b))
                    self.age[i] = self.age[j] = 0
                else:
                    origin, dest = (i, j) if p != 1 else (j, i)
                    unit = int(reserve[dest] > 0)
                    reserve[dest] -= unit
                    self.age[dest] = self.age[origin] + unit
                    self.age[origin] = 0
        return launches

    def pass_(self, codes, flux):
        lab, display = self.watches.calibrate()
        n = self.n
        events = lab[:, 4 + n :].reshape(n, self.steps, self.width)
        actual = flux.copy()
        reserve = np.minimum(1, self.bank)
        self.bank -= reserve
        launches = self.ballot(codes, reserve)
        for t in range(self.steps):
            finished = []
            for packet in self.packets:
                src, dst, mark = packet.forward(events[:, t], display[t])
                e = self.location[min(src, dst), max(src, dst)]
                actual[e] += 1 if dst < src else -1
                if mark == FULL:
                    finished.append((src, dst, packet))
            for src, dst, packet in finished:
                packet.change(src, events[dst, t], self.bank, self.drive, self.active)
        for src, dst, a, b in launches:
            e = self.location[min(src, dst), max(src, dst)]
            need_dir = -1 if src < dst else 1
            require(
                actual[e] - flux[e] == int(actual[e] - flux[e]) and flux[e] == need_dir,
                "strict",
            )
            actual[e] -= need_dir
            self.minus[dst] += 1
            self.packets.append(
                self.launch(src, dst, int(a), int(b), self.geometry, self.check, 0)
            )
            events[src, -1, MARK] = display[-1, src]
            events[src, -1, BIRTH] += 1
        # Independently check the active sources and the signed ledger at every close.
        i, j = self.endpoints.T
        np.add.at(self.charge, i, actual.astype(int))
        np.add.at(self.charge, j, -actual.astype(int))
        require(
            np.array_equal(
                self.charge,
                self.ordinary
                - self.minus
                + np.bincount([p.x for p in self.packets], minlength=n),
            ),
            "continuity",
        )
        self.bank += reserve
        require(
            int(self.age.sum() + self.bank.sum())
            + sum(sum(p.words) for p in self.packets)
            == 3 * n,
            "inventory",
        )
        self.rows.append(lab)
        return actual
