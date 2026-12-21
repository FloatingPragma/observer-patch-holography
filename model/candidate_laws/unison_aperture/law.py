"""On strict repair the equal and opposite charges become mobile."""

from pathlib import Path
import math
import sys
import numpy as np
from ..unison_tally.meters import Watches, require
from ..unison_return_field.wave import digit
from ..unison_return_field.replay import release
from ..unison_counterflow import gate
from ..unison_loom.connection import Mesh, H, central
from ..unison_loom import law as loom
from ..unison_spindle.law import Spindle, G, STEP
from ..unison import versions

LAW = "Unison aperture"
# After one stamp, two home totals, three crossing counts and N entries per edge.
# Columns 0:6 give segment count, service, transfer, current and two fringe readings.
# 6:10 give two transverse readings, share at the high end and signed conversion.
# 10:17 give population, power, phase pair, two voltages and the last analyzer.
# 17:26 are the responses to three calibration beams, in row order.
N = 26
WIDTH = 1 + 2 + 3 + 3 * N
PANELS = {
    "pilot": [(1, 63192), (1, 94192), (2, 97193)],
    "test": [(2, k) for k in (99193, 100193, 101193)],
}


def settings(panel):
    return [
        dict(level=l, seed=s, arm=a)
        for l, s in PANELS[panel]
        for a in ("keep", "erase")
    ]


def split(step):
    p = G[:3, :3]
    w = step[:3, :3]
    z = np.trace(p @ w) / 2 * np.trace((np.eye(3) - p) @ w).conjugate()
    x = abs(float(z.imag))
    require(x < 1, "singular")
    return (1 + x) / 4, (1 - x) / 4


def fringes(a, b, t, x):
    r = math.sqrt(max(0, a * (t - x) / 2))
    s = math.sqrt(max(0, b * (t + x) / 2))
    return (r + s) ** 2, (r - s) ** 2


def intensities(A):
    return float(np.sum(abs(A[0]) ** 2)), float(np.sum(abs(A[1]) ** 2))


def spin(A):
    # First intensity minus second at a balanced splitter and a quarter turn.
    c = A[0].conj() @ A[1]
    return 2 * c.real, 2 * c.imag


def fraction(A):
    a, b = intensities(A)
    return abs(A[0, 0] * A[1, 1] - A[0, 1] * A[1, 0]) ** 2 / (2 * a * b)


def rotations(turns):
    # Record the observed differences from three calibrated inputs.
    raw = []
    for r in (
        np.array([1.0, 1.0]) / np.sqrt(2),
        np.array([1.0, 1.0j]) / np.sqrt(2),
        np.array([1.0, 0.0]),
    ):
        x, y = (turns @ r).T
        p = x.conj() * y
        raw.append([2 * p.real, 2 * p.imag, abs(x) ** 2 - abs(y) ** 2])
    return np.array(raw).transpose(2, 1, 0).reshape(-1, 9)


class Field:
    width = WIDTH

    def __init__(self, info, name, arm, check, ends):
        self.home = info["neighbors"]
        self.order = info["ballots"]
        self.i, self.j = ends.T
        self.ind = {(int(i), int(j)): (k, 1) for k, (i, j) in enumerate(ends)}
        self.ind.update({(int(j), int(i)): (k, -1) for k, (i, j) in enumerate(ends)})
        self.port = np.array([self.home[i].index(j) for i, j in ends])
        self.back = np.array([self.home[j].index(i) for i, j in ends])
        self.watches = Watches(info, 1, check, WIDTH)
        self.check = check
        self.step = STEP if name == "spindle" else np.eye(5)
        self.erase = arm == "erase"
        visits = info["partners"]
        self.slot = np.array([visits[i].index(j) for i, j in ends])
        self.group = []
        self.rows = []
        self.ternary = np.zeros(len(self.home))
        self.turns = None

    def div(self, x):
        return np.bincount(self.i, x, minlength=len(self.home)) - np.bincount(
            self.j, x, minlength=len(self.home)
        )

    def capture(self, codes, turns):
        v = codes[self.i, self.slot].astype(int)
        self.fresh = np.flatnonzero(abs(v // 27 - v // 9 % 3) == 2)
        self.turns = turns

    def route(self, i, j, q):
        k, s = self.ind[i, j]
        return q * s * self.voltage[k]

    def monitor_turn(self, turn=None):
        """Optional passive instrument. No argument denotes a row exchange."""

    def monitor_piece(self, A, t, d, gain=None):
        """Observe the two directed flows and amplitude gains, including waits."""

    def crossing(self, i, j, dest, q, a, b):
        """Beam powers leaving the junction. None means capture at the home."""
        return a, b

    def move(self, pulse):
        """One unit of service. The shared turn acts before the first transfer."""
        i, j, x, q, A, phase = pulse
        k, s = self.ind[i, j]
        if x > 0 and s < 0:
            self.monitor_turn()
            i, j, A, x = j, i, A[::-1], 1 - x
        self.monitor_turn(self.turns[k, 3:, 3:])
        A = self.turns[k, 3:, 3:] @ A
        a, b = intensities(A)
        if x == 0:
            if abs(a - b) < 1.0e-12:
                a = b = (a + b) / 2
            elif a < b:
                self.monitor_turn()
                A = A[::-1]
                a, b = b, a
        old = a + b
        left = 1.0
        angle = 0.0
        way = None
        if x == 0 and a == b:
            j = max(self.home[i], key=lambda h: self.route(i, h, q))
            if self.route(i, j, q) <= 0:
                # A charge at a vertex cannot leave from rest against every field.
                self.monitor_piece(A, 1.0, 0.0)
                return (i, j, x, q, A, phase * np.exp(-1j * old * fraction(A)))
        for _ in range(80):
            if left < 1.0e-12:
                break
            k, s = self.ind[i, j]
            g = s * self.voltage[k]
            args = a, b, x, g, q, left
            result = gate.first(*args)
            if self.check:
                gate.audit(*args, result)
            kind, t, d, f, h = result
            require(0 < t <= left + 1.0e-9 and abs(d) <= t + 1.0e-10, "local")
            u, v = fringes(a, b, t, d)
            angle += (u - v) * fraction(A)
            gain = np.array([math.sqrt(f / a), math.sqrt(h / b)])
            self.monitor_piece(A, t, d, gain)
            A = A * gain[:, None]
            self.totals[k, :6] += 1, t, s * d, q * s * d, u, v
            self.voltage[k] -= s * q * d
            self.logwork += (f + h) - (a + b)
            left -= t
            a, b = f, h
            x += d
            if kind == "end":
                if x < 0.5:
                    i, j = j, i
                    a, b = b, a
                    self.monitor_turn()
                    A = A[::-1]
                require(a > b, "simultaneous halt")
                self.hits[j, self.home[j].index(i)] += 1
                if way is None:
                    exits = [l for l in self.home[j] if l != i]
                    first, second = [self.route(j, l, q) for l in exits]
                    dest = exits[int(second > first)]
                    way = {i: dest, dest: i}

                else:
                    dest = way[i]
                powers = self.crossing(i, j, dest, q, a, b)
                if powers is None:
                    return None
                if powers != (a, b):
                    f, h = powers
                    gain = np.sqrt([f / a, h / b])
                    self.monitor_piece(A, 0.0, 0.0, gain)
                    A = A * gain[:, None]
                    a, b = f, h
                i, j, x = j, dest, 0.0
        else:
            raise ValueError("chatter")
        require(-1.0e-9 <= x <= 1 + 1.0e-9, "share")
        if self.erase:
            A = np.diag(np.sqrt([a, b])).astype(complex)
        return (i, j, x, q, A, phase * np.exp(-1j * angle))

    def key(self, p):
        """Serialize competing uses of a meter from opening data."""
        i, j, x, q, A, z = p
        a, b = intensities(A)
        u, v = self.order[i], self.order[j]
        return min(u, v), max(u, v), q, u, x, a, b, z.real, z.imag

    def transport(self):
        return [self.move(p) for p in sorted(self.group, key=self.key)]

    def run(self, flux, background):
        # Strict balance converts the two charges in place. All other stock
        # transfers keep their usual electric contribution. Birth is last.
        self.ternary += self.div(flux)
        base = flux.copy()
        base[self.fresh] = 0
        self.start = background + base
        self.voltage = self.start.copy()
        self.totals = np.zeros((len(flux), N))
        self.hits = np.zeros((len(self.home), 3))
        self.logwork = 0.0
        group = self.transport()
        active = (self.start - self.voltage) @ (self.start + self.voltage) / 2
        require(abs(active - self.logwork) < 1.0e-7, "work")
        for k in self.fresh:
            i, j, q = int(self.i[k]), int(self.j[k]), int(-flux[k])
            require(abs(q) == 1, "birth")
            a, b = split(self.step)
            A = np.diag(np.sqrt([a, b])).astype(complex)
            group.extend(((i, j, 0.0, q, A, 1.0 + 0j), (j, i, 0.0, -q, A, 1.0 + 0j)))
            self.totals[k, 9] = q
        self.group = group
        return base - self.totals[:, 3]

    def record(self, e):
        # Every entry is an aggregate. Never record the order or a packet index.
        lab, display = self.watches.calibrate()
        if self.watches.index >= 2:
            lab[:, -WIDTH] = display[0]
        n = len(self.home)
        pop = np.zeros(n)
        charge = np.zeros(n)
        for i, j, x, q, A, z in self.group:
            a, b = intensities(A)
            k, s = self.ind[i, j]
            self.totals[k, 6:8] += spin(A if s > 0 else A[::-1])
            self.totals[k, 8] += x if s > 0 else 1 - x
            self.totals[k, 16] += a - b if s > 0 else b - a
            self.totals[k, 10:14] += 1, a + b, z.real, z.imag
            pop[i] += 1 - x
            pop[j] += x
            charge[i] += q * (1 - x)
            charge[j] += q * x
        g = central(e)
        require(max(abs(self.voltage - g)) < 1.0e-7, "field")
        require(max(abs(self.div(g) - self.ternary - charge)) < 1.0e-7, "divergence")
        self.totals[:, 17:] = rotations(self.turns[:, 3:, 3:])
        self.totals[:, 14] = self.start
        self.totals[:, 15] = g
        out = np.zeros((n, 3, N))
        out[self.i, self.port] = self.totals
        out[self.j, self.back] = self.totals
        for c in (2, 3, 9, 14, 15):
            out[self.j, self.back, c] *= -1
        lab[:, -WIDTH + 1 :] = digit(
            np.column_stack((pop, charge, self.hits, out.reshape(n, -1)))
        )
        self.rows.append(lab)
        return lab


def trial(name, level, seed, arm, service=None, reverse=False, *, apparatus=Field):
    base, stream = {"spindle": (Spindle, 638), "loom": (loom.Loom, 637)}[name]
    store = {}

    class Local(Mesh):
        def __init__(self, info):
            super().__init__(info)
            store["field"] = apparatus(info, name, arm, reverse, self.ends)

        def step(self, u, e, flux, gradient=None):
            m = store["field"]
            z = m.run(flux, central(e) - H * central(gradient))
            new = super().step(u, e, z, gradient)
            store["journal"] = m.record(new[1])
            return new

    class Record(base):
        def interact(self, codes, turns, links, flux):
            store["field"].capture(codes, turns)
            super().interact(codes, turns, links, flux)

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
