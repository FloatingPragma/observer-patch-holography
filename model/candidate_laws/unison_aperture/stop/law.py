"""Optional pressure brake for the existing mobile charges of Unison Aperture."""

from pathlib import Path
import sys
import numpy as np
from ...unison_tally.meters import OPEN, OTHER, require
from ...unison_return_field.wave import digit
from ...unison_return_field.replay import release
from ...unison_counterflow import gate
from .. import law as base_law

LAW = "Unison Aperture stop"
PANELS = {
    "pilot": [(1, 63192), (2, 97193)],
    "test": [(2, k) for k in (99193, 100193, 101193)],
}
WIDTH = base_law.WIDTH + 6


def settings(panel):
    return [
        dict(level=l, seed=s, arm=a)
        for l, s in PANELS[panel]
        for a in ("aligned", "axial")
    ]


def aim(v, sign, full):
    x, y, z = v
    if not full:
        return np.eye(2) if z * sign >= 0 else np.eye(2)[::-1]
    # The larger projection goes on the arm facing the pressure.
    H = np.array([[z, x - 1j * y], [x + 1j * y, -z]])
    _, W = np.linalg.eigh(H)
    return W.conj().T[::-1] if sign > 0 else W.conj().T


class Field(base_law.Field):
    width = WIDTH

    def __init__(self, info, name, arm, check, ends):
        super().__init__(info, name, "keep", check, ends)
        require(arm in ("aligned", "axial"), "brake setting")
        self.aligned = arm == "aligned"
        self.ready = set()
        self.gain = None

    def run(self, flux, background):
        # Use the previous public readings to arm the detector.
        # Only a single interior occupant is eligible for the full hold.
        self.control = np.zeros((len(flux), 2))
        self.turns = self.turns.copy()
        self.attempt = {}
        waiting = self.ready
        self.ready = set()
        if self.rows and self.gain is not None:
            panel = self.rows[-1][:, -self.width :][:, :WIDTH]
            bank = panel[:, 6:-6].reshape(len(self.home), 3, -1)
            for k, (i, j) in enumerate(zip(self.i, self.j)):
                r = bank[i, self.port[k]]
                if r[10] != 1000000 or min(r[8], 1000000 - r[8]) < 100:
                    continue
                if k in waiting:
                    self.control[k, 0] = 3
                    self.turns[k, 3:, 3:] = np.eye(2)
                    continue
                count, rem = divmod(int(panel[i, 0] - self.open[i]), int(self.gain[i]))
                require(rem == 0, "calibration")
                if count % 8 != 5:
                    continue
                if max(bank[i, :, 10].sum(), bank[j, :, 10].sum()) > 1000000:
                    continue
                q = np.sign(panel[i, 2])
                v = r[[6, 7, 16]] * 1.0e-6
                if q == 0 or np.linalg.norm(v) < 0.0001:
                    continue
                self.attempt[k] = (int(q), v)
        return super().run(flux, background)

    def move(self, pulse):
        i, j, x, q, A, z = pulse
        k, s = self.ind[i, j]
        # A latched charge is left in place for one whole service.
        # The same two readers keep running, with no impulse or turn.
        if self.control[k, 0] == 3:
            a, b = base_law.intensities(A)
            require(abs(a - b) < 1.0e-8, "latched")
            self.monitor_piece(A, 1.0, 0.0)
            u, v = base_law.fringes(a, b, 1.0, 0.0)
            self.totals[k, :6] += 1, 1, 0, 0, u, v
            return i, j, x, q, A, z * np.exp(-1j * (u - v) * base_law.fraction(A))
        if k not in self.attempt:
            return super().move(pulse)
        charge, p = self.attempt.pop(k)
        require(q == charge, "polarity")
        if s < 0:
            i, j, x, A = j, i, 1 - x, A[::-1]
        g = self.voltage[k]
        goal = 1 if charge * round(g, 6) <= 0 else -1
        self.turns[k, 3:, 3:] = turn = aim(p, goal, self.aligned)
        self.control[k, 0] = 1
        B = turn @ A
        a, b = base_law.intensities(B)
        args = (a, b, x, g, q, 1.0)
        result = gate.first(*args)
        kind, t, d, f, h = result
        if kind != "turn":
            return super().move(pulse)
        if self.check:
            gate.audit(*args, result)
        # The first equality switches off the voltage coupling. No power
        # or frequency is set by the controller.
        self.control[k] = 2, t
        self.ready.add(k)
        if s < 0:
            self.monitor_turn()
        self.monitor_turn(turn)
        u, v = base_law.fringes(a, b, t, d)
        angle = (u - v) * base_law.fraction(B)
        gain = np.sqrt([f / a, h / b])
        self.monitor_piece(B, t, d, gain)
        B = B * gain[:, None]
        self.monitor_piece(B, 1 - t, 0.0)
        p, r = base_law.fringes(f, h, 1 - t, 0.0)
        angle += (p - r) * base_law.fraction(B)
        self.totals[k, :6] += 2, 1.0, d, q * d, u + p, v + r
        self.voltage[k] -= q * d
        self.logwork += (f + h) - (a + b)
        return i, j, x + d, q, B, z * np.exp(-1j * angle)

    def record(self, e):
        lab = super().record(e)
        if self.gain is None and np.all(lab[:, OPEN] > 0):
            self.open = lab[:, OPEN].copy()
        if self.gain is None and np.all(lab[:, OTHER] > 0):
            self.gain = lab[:, OTHER] - self.open
        out = np.zeros((len(self.home), 3, 2))
        out[self.i, self.port] = self.control
        out[self.j, self.back] = self.control
        self.rows[-1] = np.column_stack((lab, digit(out.reshape(len(self.home), 6))))
        return self.rows[-1]


def trial(name, level, seed, arm, service=None, reverse=False):
    return base_law.trial(name, level, seed, arm, service, reverse, apparatus=Field)


if __name__ == "__main__":
    root, ld = map(Path, sys.argv[1:3])
    root.mkdir(exist_ok=True, parents=True)
    for panel in sys.argv[3:] or PANELS:
        release(root / panel, ld, LAW, settings(panel), trial)
