"""Admit the selected stock while the two bridges to the middle receiver stay active."""

from math import sqrt

import numpy as np
from scipy.linalg import block_diag, expm
from scipy.special import betainc

from ...dynamics import RATE
from ..port_crossings import experiment, junction, occupied, payment, transport
from ..port_motion import handover, ports
from . import reader

I = np.eye(72)
B = I[:, 24:48]
A = (I[:, :24]+I[:, 48:])/sqrt(2)
D = np.eye(96)[:, :24]
for _columns in (I, A, B, D):
    _columns.setflags(write=False)


def bridge(h, s):
    m = h.copy()
    m[24:48, :24] *= s
    m[24:48, 48:] *= s
    m[:24, 24:48] *= s
    m[48:, 24:48] *= s
    return m


def background(h, n=reader.STEPS):
    """Apply one exposure after each step. Include the occupied blank at every switch."""
    off = bridge(h, 0)
    x = B
    work, old = 0., 0.
    for s in betainc(9, 5, np.arange(1, n+1)/n):
        work += (s-old)*handover.mean(h-off, x)
        e, v = np.linalg.eigh(off+s*(h-off))
        x = v @ (np.exp(-1j*e)[:, None]*(v.conj().T @ x))
        old = s
    e, v = np.linalg.eigh(h)
    cost = handover.mean(h, x)-handover.mean(off, B)
    if abs(cost-work) > 1e-9 or np.linalg.norm(x.conj().T @ x-np.eye(24)) > 1e-9:
        raise ValueError("Unbalanced ramp")
    floor = float(e[:24].sum()-np.trace(off[24:48, 24:48]).real)
    return x, dict(steps=n, switch=work, change=cost, floor=floor,
                   leak=float(np.linalg.norm(v[:, 24:].conj().T @ x)),
                   common=float(np.linalg.norm(A.T @ x)))


def prepare(h, gates, z):
    """Keep both unseen partners and condition on the measured difference arm."""
    initial, flags = handover.prepare(h[:24, :24], z)
    x = handover.send(initial)
    paths = experiment.alternatives(gates, transport.frames()[0][:2])
    plus, minus = junction.compare(payment.wrap(paths), x, x)
    rate = float(np.trace(minus).real)
    if abs(np.trace(plus)+rate-1) > 1e-10:
        raise ValueError("Missing comparison outcome")
    return junction.factor(minus/rate), dict(both=flags["success"]**2, difference=rate,
                                             preparation=flags, meter=payment.prices(x, x))


def couple(h, r=1):
    """Equal, reversed or one-sided feed. The prepared donor remains active too."""
    m = h[:24, :24]
    f = np.pad((I[:, :24]+r*I[:, 48:])/sqrt(1+r*r), ((24, 0), (0, 0)))
    w = RATE*(f @ D.T+D @ f.T)
    joint = block_diag(m, h)+w
    return expm(-2j*joint), w


def admit(h, x, y, r=1):
    """Separate the 24 occupied columns from the extra density including references."""
    u, w = couple(h, r)
    blank = u @ np.vstack((np.zeros((24, 24)), x))
    added = u @ D @ y
    m = h[:24, :24]
    records = []
    for z, initial in ((blank, handover.mean(h, x)), (added, handover.mean(m, y))):
        donor = handover.mean(m, z[:24])
        receiver = handover.mean(h, z[24:])
        switch = -handover.mean(w, z)
        if abs(donor+receiver-initial-switch) > 1e-9:
            raise ValueError("Unbalanced admission")
        records.append(dict(initial=initial, donor=donor, receiver=receiver, switch=switch,
                            retained=float(np.linalg.norm(z[:24])**2),
                            middle=float(np.linalg.norm(B.T @ z[24:])**2)))
    return blank[24:], added[24:], dict(background=records[0], addition=records[1])


class Bank:
    def __init__(self, side):
        self.side = side
        self.links = ports.links(3 if side else -3)
        self.gates = transport.turns(self.links)
        self.h = occupied.guide(side, settings=((-2, 1, 3), (-1, 0, 2))[side])
        self.x, self.record = background(self.h)

    def inputs(self, emitted, law):
        z, invalid = law.receive(emitted, self.side)
        if invalid > 1e-20:
            raise ValueError("Expected one stock")
        return prepare(self.h, self.gates, z)
