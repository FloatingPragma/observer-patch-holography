"""An external coherent charge meter during preparation, absent throughout the scored flight."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import schur

from ....base import calendar
from . import charge as c
from . import replay

LAYOUTS = (((0, 7, 8), (3, 4, 8)), ((0, 4, 5), (0, 4, 8)))
METERS = (((2, 9220, 1.68682541), (0, 15081, 3.03817207), (4, 49865, 2.41478976)),
          ((6, 15837, 2.55691501), (8, 19322, 5.12274012), (7, 48362, 1.68561974)))
RECEIVERS = ((1, 3), (8, 6))
ROUNDS = (1, 2, 4, 8, 16, 32)
ANGLE = 1/512


def alternating():
    """Unnormalized successful branch of the repeated odd tests on a sharp 123."""
    from itertools import permutations

    words = list(permutations((1, 2, 3)))
    v = np.eye(6)[0]
    for j in range(48):
        k = j % 2
        flip = [words.index(w[:k]+w[k:k+2][::-1]+w[k+2:]) for w in words]
        v = (v-v[flip])/2
    return v


def balance_limit():
    """Bound colour imbalance after the actual finite sequence of odd replies."""
    v = alternating()
    det = np.array([1., -1., -1., 1., 1., -1.])/6
    # Compare in the 36 ordinary words of two blocks. The determinant
    # component passes both balance checks after any charge filter.
    return np.linalg.norm(np.kron(v, v)-np.kron(det, det))+1e-14


def launches(offset):
    # Before normalizing, the two-triple ideal amplitude is 1/6.
    _, determinant = calendar.projection()
    start = np.zeros((84, 5, 2))
    for j, layout in enumerate(LAYOUTS[offset]):
        i = c.LAYOUTS.index(layout)
        p = np.flatnonzero(~c.LOWER[i])
        assert p[2]-p[0] == p[5]-p[3] == 2
        start[i, :, j] = determinant/6
    return start.reshape(c.DIM, 2)


def rotated(u, seat, angle=ANGLE):
    """The one-arm meter phase uses only the chosen observer's charge after the list."""
    negative = np.repeat(c.LOWER[:, seat], 5)
    return np.exp(1j*angle*negative[:, None])*u


@dataclass
class Powers:
    phases: np.ndarray
    axes: np.ndarray

    @classmethod
    def resolve(cls, u):
        t, axes = schur(u, output="complex")
        phases = t.diagonal()/abs(t.diagonal())
        assert np.linalg.norm((axes*phases) @ axes.conj().T-u) < 1e-11
        return cls(phases, axes)

    def advance(self, x, n):
        phase = np.exp(1j*n*np.angle(self.phases))
        return self.axes @ (phase[:, None]*(self.axes.conj().T @ x))


def collider(offset, groups=c.LIST):
    u = np.eye(c.DIM, dtype=complex)
    for gate in replay.compressed(replay.stored(), offset, groups):
        u = gate @ u
    return u


def prepare(offset, angle=ANGLE, late=0, *, groups=c.LIST):
    """Both sharp launches, including every probability of retaining a sum answer."""
    u = collider(offset, groups)
    off = Powers.resolve(u)
    on = [Powers.resolve(rotated(u, seat, angle)) for seat, _, _ in METERS[offset]]
    x = launches(offset)
    kept = [np.sum(abs(x)**2, axis=0)]
    for scale in ROUNDS:
        for (_, duration, phase), active in zip(METERS[offset], on, strict=True):
            n = duration*scale+late
            a = off.advance(x, n)
            b = active.advance(x, n)*np.exp(-1j*phase*scale)
            x, failed = (a+b)/2, (a-b)/2
            kept.append(np.sum(abs(x)**2, axis=0))
            np.testing.assert_allclose(kept[-1]+np.sum(abs(failed)**2, axis=0), kept[-2],
                                       rtol=1e-11, atol=1e-17)
    return x, np.array(kept), off


def direct(offset, *, groups=c.LIST):
    """Power the independent OPH release by squaring, without any phase selection."""
    _, u, _ = c.sweep(offset, groups=groups)
    x = launches(offset)
    pairs = []
    for seat, n, phase in METERS[offset]:
        a = np.linalg.matrix_power(u, n)
        b = np.exp(-1j*phase)*np.linalg.matrix_power(rotated(u, seat), n)
        pairs.append((a, b))
    for scale in ROUNDS:
        for a, b in pairs:
            x = ((a+b)/2) @ x
        if scale != ROUNDS[-1]:
            pairs = [(a @ a, b @ b) for a, b in pairs]
    return x


def marked(offset):
    """A retained record of the arm replaces the sum map by an incoherent mixture."""
    _, u, _ = c.sweep(offset)
    x = launches(offset)
    rho = np.einsum("ic,jc->cij", x, x.conj())
    pairs = []
    for seat, n, _ in METERS[offset]:
        pairs.append((np.linalg.matrix_power(u, n), np.linalg.matrix_power(rotated(u, seat), n)))
    for scale in ROUNDS:
        for a, b in pairs:
            rho = (a @ rho @ a.conj().T+b @ rho @ b.conj().T)/4
        if scale != ROUNDS[-1]:
            pairs = [(a @ a, b @ b) for a, b in pairs]
    return rho
