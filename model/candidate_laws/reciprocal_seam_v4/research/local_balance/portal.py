"""Operate one address and its reference store, retaining the occupied background."""

import numpy as np
from scipy.linalg import block_diag, expm

from ..turning_scale import frame as f, source
from ..two_lane import counts

PORTS = ((0, 0), (0, 1), (1, 0), (1, 1))
DELAYS = (1, 3, 7, 26)
SHEAR = 2*np.ones((3, 3), dtype=int)-np.eye(3, dtype=int)


def indices(changed):
    k = (f.GRID @ SHEAR) % 4 if changed else f.GRID
    return np.ravel_multi_index(k.T, (4, 4, 4))


def background():
    """Keep the coherences of each prepared pair of opposite pitches."""
    _, _, sectors = source.fill()
    out = np.zeros((256, 256), complex)
    for (waves, _), block in zip(f.reversal_pairs(), sectors, strict=True):
        sites = np.ravel_multi_index(np.array(waves).T, (4, 4, 4))
        ids = (4*sites[:, None]+np.arange(4)).ravel()
        out[np.ix_(ids, ids)] = block
    return out


class Receiver:
    def __init__(self, filled, changed=False):
        order = indices(changed)
        ids = (4*order[:, None]+np.arange(4)).ravel()
        self.rho = filled[np.ix_(ids, ids)]
        self.h = np.stack([f.block(f.GRID[i])-7*f.G*f.I for i in order])
        self.step = np.stack([expm(-1j*h) for h in self.h])
        self.position = np.column_stack([f.columns(k) for k in f.GRID])
        self.copies = {}

    def release(self, bank, line):
        v = np.tile(f.port(bank, line), 64)/8
        selected = self.rho @ v
        if not bank:
            selected = v-selected
        return v, selected, float(np.vdot(v, selected).real)

    def returns(self, bank, line, length):
        """One coherent arm contains a successful transfer and a reverse contact."""
        v, selected, p = self.release(bank, line)
        a = selected.reshape(64, 4)
        pulse = self.step.conj().transpose(0, 2, 1) if bank else self.step
        for _ in range(length):
            yield p, np.vdot(v, a.ravel())
            a = np.einsum("kij,kj->ki", pulse, a)

    def positions(self, bank, line, t):
        """Work in the actual 256 seats after collecting the local delivery bit."""
        if t not in self.copies:
            u = self.position @ block_diag(*np.linalg.matrix_power(self.step, t))
            blank = np.diag(u @ self.rho @ u.conj().T).real
            self.copies[t] = u, blank.reshape(64, 4).mean(axis=1)
        u, blank = self.copies[t]
        _, selected, p = self.release(bank, line)
        change = np.sum(abs((u @ selected).reshape(64, 4))**2, axis=1)/p
        return p, blank, blank+(-1)**bank*change/4


def clocks(apparatus, rng):
    out = []
    for bank, line in PORTS:
        ref = counts.calibrate(rng)
        hits = [[counts.draw(rng, (1+p+s*2*w)/4) for w in (z.real, z.imag) for s in (1, -1)]
                for p, z in apparatus.returns(bank, line, 384)]
        out.append(dict(bank=bank, line=line, calibration=ref, hits=hits))
    return out
