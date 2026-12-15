"""An elastic contact on a projected pair of travelling modes."""

from functools import lru_cache
from math import pi

import numpy as np
from scipy.linalg import eigh

from ... import guide
from ..packet import bank

LENGTH = 2048
DURATION = 3072
HARMONICS = np.arange(1, 64, 2)
PITCHES = (96, 320, 192)
CONTROLS = dict(ordinary={}, slower=dict(speed=.75*bank.SLOPE),
                weaker=dict(strength=.75), reduced=dict(gain=.8*guide.RATE),
                bypass=dict(gain=0.))


def aperture(pitch):
    """Charge and neutral mode indices in a block of fixed total momentum."""
    top = int(LENGTH/pi)
    p = np.arange(pitch-top, top+1)
    return p, pitch-p


def pitches(n, indices):
    return 2*pi*indices/(LENGTH*2**n)


def neutral(n, k):
    """Positive frequency from the trace of the relative two-turn colour walk."""
    return 2**n*np.arcsin(abs(np.sin(k/2))/np.sqrt(2))


def charged(n, k, speed, strength):
    """Lowest energy and contact amplitude on the packet's parity port."""
    link = (1+(1-np.cos(k))**2/2)[:, None, None]*np.eye(n)-2*np.eye(n, k=-1)
    values, vectors = np.linalg.eigh(link[:, :, ::-1])
    pole = np.argmin(abs(values), axis=1)
    i = np.arange(len(pole))
    w = vectors[i, :, pole]
    rest = values[i, pole]*guide.RATE*strength*2**n/4
    energy = np.hypot(rest, 2**n*speed*np.sin(k))
    port = abs(w @ bank.profile(n))*np.sqrt(.5+.5*rest/energy)
    return energy, port


def launch(p):
    """Plane centre, localized separation. The colour mark starts behind the charge."""
    a = np.where(abs(p) < 8, np.cos(pi*p/16), 0.)
    return (a/np.linalg.norm(a))*np.exp(-.5j*pi*p)


class Collision:
    def __init__(self, n, pitch, *, speed=bank.SLOPE, strength=1., gain=guide.RATE):
        self.n, self.pitch, self.gain = n, pitch, gain
        self.p, self.q = aperture(pitch)
        self.initial = launch(self.p)
        self.mark = neutral(n, pitches(n, self.q))
        self.charge, port = charged(n, pitches(n, self.p), speed, strength)
        self.tap = port/np.sqrt(LENGTH)
        self.free = self.charge+self.mark
        if gain:
            self.levels, self.basis = eigh(self.generator(), driver="evd")
        else:
            self.levels, self.basis = self.free, None

    def generator(self):
        return np.diag(self.free)+self.gain*np.outer(self.tap, self.tap)

    def travel(self, amplitude, duration):
        phase = np.exp(-1j*duration*self.levels)
        if self.basis is None:
            return phase*amplitude
        return self.basis @ (phase*(self.basis.T @ amplitude))

    def panel(self, duration=DURATION):
        output = self.travel(self.initial, duration)
        arrays = np.stack((self.initial, output))
        weights = abs(arrays)**2
        terminal = abs(arrays @ self.tap)**2
        return weights, terminal


@lru_cache(maxsize=24)
def experiment(n, pitch, control):
    """The constant stock fee is common to the entire block and drops out."""
    s = Collision(n, pitch, **CONTROLS[control])
    weights, terminal = s.panel()
    angles = np.sin(s.mark[:, None]*HARMONICS)
    return weights, terminal, (1+weights @ angles)/2
