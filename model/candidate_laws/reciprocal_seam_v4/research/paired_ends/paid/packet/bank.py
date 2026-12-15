"""Source and detectors on a periodic three-dimensional guide."""

from functools import lru_cache
from itertools import combinations

import numpy as np

from ... import guide
from .. import spatial

PITCHES = (32, 128)
FLIGHT = 64
SIZE = 512
SEED = 4077605821
OFFSET = .09
SLOPE = spatial.SLOPE
BINS = np.arange(-4, 5)
WINDOW = np.cos(np.pi*BINS/10)/np.sqrt(5)
OFFSETS = np.stack(np.meshgrid(BINS, BINS, BINS, indexing="ij"), axis=-1).reshape(-1, 3)
ENVELOPE = np.prod(WINDOW[OFFSETS+4], axis=1)
PLUS = np.array([1., 1.])/np.sqrt(2)
TAPS = np.array([PLUS, [PLUS[0], -PLUS[1]], [PLUS[0], 1j*PLUS[1]]])
HARMONICS = np.arange(1, 20, 2)


def wave(n, pitch):
    return (OFFSETS+[0, 0, pitch])*(2*np.pi/(SIZE*2**n))


def profile(n):
    """Two forward and backward solves on the wiring, starting at an end."""
    t = np.eye(n)-2*np.eye(n, k=-1)
    w = np.eye(n)[0]
    for _ in range(2):
        w = np.linalg.solve(t.T, np.linalg.solve(t, w))
        w /= np.linalg.norm(w)
    return w


def mask(n, gap):
    """Overlap of a quarter-box tap and a full packet, along one coordinate."""
    length = SIZE*2**n
    diff = BINS[None, :]-BINS[:, None]+gap
    return (WINDOW @ (.25*np.sinc(diff/4)/np.sinc(diff/length)))


def collector(n, pitch, standing):
    """A normalized aperture. Symmetric sites have half-integer coordinates."""
    basic = mask(n, 0)
    norm = basic @ WINDOW
    axial = basic
    if standing:
        # Project onto the normalized sum of both restricted carriers.
        axial = basic+mask(n, 2*pitch)
    denominator = norm*np.sqrt((2 if standing else 1)*(axial @ WINDOW))
    i, j, k = (OFFSETS+4).T
    return basic[i]*basic[j]*axial[k]/denominator


def rotate(admit, angle):
    """Lift the one-mode switch to every outcome of the occupied input pair."""
    x, y = np.sqrt([admit, 1-admit])
    u = np.array([y, x, 0., 0.])
    v = np.array([0., 0., x, y])
    shared = np.column_stack((u, v))
    c, s = np.cos(angle), np.sin(angle)
    turn = np.eye(4)+shared @ (np.array([[c, s], [-s, c]])-np.eye(2)) @ shared.T
    return {ij: np.linalg.det(turn[list(ij)][:, [0, 2]])**2
            for ij in combinations(range(4), 2)}


class Bank:
    """Full internal generator on the source support, including the spatial correction."""

    def __init__(self, n, pitch, *, speed=SLOPE, strength=1., handed=1):
        self.n, self.pitch = n, pitch
        k = wave(n, pitch)
        t = 2**n
        self.motion = speed*t*np.sin(k)*[1, 1, handed]
        diagonal = 1+np.sum((1-np.cos(k))**2, axis=1)/2
        # The internal reversal J makes (dI-2S)J real symmetric.
        link = diagonal[:, None, None]*np.eye(n)-2*np.eye(n, k=-1)
        roots, modes = np.linalg.eigh(link[:, :, ::-1])
        rest = roots*t*(guide.RATE*strength/4)
        self.energy = np.hypot(rest, np.linalg.norm(self.motion, axis=1)[:, None])
        self.weights = (profile(n) @ modes)**2
        self.select = (1+rest/self.energy)/2
        self.measure = ENVELOPE[:, None]**2*self.weights
        self.admit = float(np.sum(self.measure*self.select))
        self.transfer = rotate(self.admit, 2*guide.RATE)

    def spectrum(self, forward):
        fraction = self.select if forward else 1-self.select
        return self.measure*fraction/(self.admit if forward else 1-self.admit)

    def work(self, side, forward, fee=OFFSET):
        """Conditional changes in one bank. Units are radians per T counts."""
        price = self.energy+side*(fee if forward else -fee)
        weights = self.spectrum(forward)
        signals = np.array([np.sum(weights*np.sin(j*price/2)) for j in HARMONICS])
        return np.sum(weights*price), (1+signals)/2

    def bill(self, angle, *, fee=OFFSET, field=0.):
        """Positive, negative and neutral branches, including neutral disturbances."""
        p = rotate(self.admit, angle)
        forward = self.work(1, True, 0.)[0]
        reverse = self.work(1, False, 0.)[0]
        heat = forward+reverse
        entries = []
        for (i, j), prob in p.items():
            sign = int(j < 2)-int(i >= 2)
            if sign:
                each = forward if sign > 0 else reverse
                left, right = each+sign*fee, each-sign*fee
            else:
                left, right = heat*i, heat*(j-2)
            increment = sign**2*field
            entries.append(dict(seats=[i, j], sign=sign, prob=prob, left=left, right=right,
                                field=increment, switch=left+right+increment))
        return entries

    def amplitudes(self, side, offset, *, elapsed=SIZE, chirality=1, standing=False):
        phase = np.exp(-1j*side*elapsed*self.energy)
        scalar = np.sum(self.weights*self.select*phase, axis=1)
        other = np.sum(self.weights*phase/(2*self.energy), axis=1)
        spin = np.einsum("ki,ijl,l->kj", self.motion, guide.SPIN, PLUS)
        projected = scalar[:, None]*PLUS-1j*chirality*other[:, None]*spin
        phase_shift = np.exp(2j*np.pi*offset*(self.pitch+OFFSETS[:, 2]))
        envelope = collector(self.n, self.pitch, standing)*ENVELOPE*phase_shift
        return (TAPS.conj() @ (envelope @ projected))/np.sqrt(2*self.admit)


@lru_cache(maxsize=24)
def bank(n, pitch, **options):
    return Bank(n, pitch, **options)


def flight(n, side, **options):
    """Rates for a single localized flight and two overlapping independent launches."""
    signal = bank(n, FLIGHT, **options)
    probes = np.array([signal.amplitudes(side, offset, elapsed=delay, chirality=sign)
                       for delay, offset in ((0, 0), (SIZE, side/4), (SIZE, -side/4))
                       for sign in (1, -1)]).reshape(3, 2, 3)
    amplitudes = np.column_stack([
        bank(n, k, **options).amplitudes(side, np.sign(k)*side/4, standing=True)[:2]
        for k in (FLIGHT, -FLIGHT)
    ])
    together = np.empty((2, 2))
    for i, j in np.ndindex(2, 2):
        out = .5*np.eye(2)+side*amplitudes @ np.diag([i, j]) @ amplitudes.conj().T
        together[i, j] = np.linalg.det(out).real
    return .5+side*abs(probes)**2, together, amplitudes
