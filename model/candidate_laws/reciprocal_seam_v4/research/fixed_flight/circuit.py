"""Local charge release and equal-charge colour exchange on one signed circuit."""

from math import pi, sqrt

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix, eye, kron
from scipy.sparse.linalg import expm_multiply

from ....reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from ...dynamics import RATE
from ..active_recoil import compensation, meters
from ..port_crossings import occupied
from .plan import FLIGHT, SIZE, TRIALS


def tag_step():
    """Only the location of colour 2 among colour 1 changes. The electric field is fixed."""
    if CHARGE_THIRDS[2] != CHARGE_THIRDS[1]:
        raise ValueError("The tag carries charge")
    h = np.zeros((2*SIZE, 2*SIZE))
    for j in range(len(h)):
        k = (j+1) % len(h)
        # One signed exchange per marked link. The diagonal terms cancel.
        gain = -RATE if j % 2 == 0 else RATE
        for a, b in ((j, k), (k, j)):
            turn = swap_term(2, 1, 0)
            if (turn.left, turn.right, turn.flux) != (1, 2, 0):
                raise ValueError("Unmatched tag write")
            h[a, a] += gain
            h[b, a] -= gain
    return expm(-1j*h)


def tag_calibration(step, rng):
    initial = np.eye(len(step))[:, 0]
    p = abs(step @ step @ initial)**2
    indices = np.arange(len(step))
    distance = np.minimum(indices, len(step)-indices)
    return int(rng.binomial(TRIALS, p @ (distance/SIZE)**2))


def route(side, *, scale=1.):
    """Repeat an actual A,B,A contact at full gain, counting every shared A once."""
    free = occupied.guide(side, settings=(0, 0, 0))
    h = compensation.supplied(free, 1)
    # Compensated electric increments vanish. Scale the signed contacts alone.
    h[:24, :24] *= scale
    h[24:48, 24:48] *= scale
    here = csr_matrix(h[:48, :48])
    hop = np.zeros((48, 48), complex)
    hop[24:, :24] = h[24:48, 48:]
    onward = kron(csr_matrix(np.roll(np.eye(SIZE), -1, axis=0)), csr_matrix(hop))
    return (kron(eye(SIZE), here)+onward+onward.conjugate().T).tocsr()


class Release:
    """Propagate every column on A₀ and B₀. Other sources are their translates."""

    def __init__(self, h):
        self.h = h
        n = FLIGHT[-1]
        local = np.eye(h.shape[0], 48)
        steps = expm_multiply(-1j*h, local, start=0, stop=n, num=n+1)
        self.pulse = steps.reshape(n+1, SIZE, 48, 48)
        self.waves = np.fft.fft(self.pulse, axis=1)
        if np.max(abs(self.waves.conj().swapaxes(2, 3) @ self.waves-np.eye(48))) > 1e-10:
            raise ValueError("Incomplete wave transfer")

    def terminal(self, t, y, launch, q, rng, *, phase=0.):
        """Collect one spatial port. A change of detector phase acts on B only."""
        read = plane(q)
        idx = int(np.argmax(abs(np.fft.fft(read))))
        u = self.waves[t, idx]
        take = np.vdot(read, launch)
        extra = take*u[:, :24] @ y
        blank = u[:, 24:]
        p = [coincidence(z, phase) for z in (blank, np.column_stack((blank, extra)))]
        return rng.binomial(TRIALS, p).tolist()

    def localized(self, t, y, rng):
        """Count each bank separately. The occupied reference includes every B launch."""
        u = self.pulse[t]
        blank = u[:, :, 24:].reshape(SIZE, 2, 24, 24)
        bg = (abs(blank)**2).sum(axis=(0, 2, 3))/24
        extra = (u[:, :, :24] @ y).reshape(SIZE, 2, 24, -1)
        loaded = bg+(abs(extra)**2).sum(axis=(2, 3))/24
        p = np.stack((np.tile(bg, SIZE), loaded.ravel()))
        return rng.binomial(TRIALS, p).tolist()


def plane(q):
    """A phase ramp on the outputs of a balanced tree."""
    return np.exp(1j*q*np.arange(SIZE))/sqrt(SIZE)


def launch(mode, rng):
    """Two independent comparisons on disjoint neighbouring pairs at release."""
    v = plane(2*pi*mode/SIZE)
    p = [float(np.linalg.norm(v[::2]+f*v[1::2])**2/2) for f in (1, -1j)]
    return v, rng.binomial(TRIALS, np.clip(p, 0., 1.)).tolist()


def coincidence(z, phase):
    """A middle click and two signed output differences on separate copies."""
    a = z[:24]
    b = np.exp(-1j*phase)*meters.Z @ z[24:]
    p = [np.linalg.norm(b)**2/24]
    for f in (1, 1j):
        plus, minus = [np.linalg.norm((a+s*f*b)/sqrt(2))**2/24 for s in (1, -1)]
        p.append((1+plus-minus)/2)
    return p
