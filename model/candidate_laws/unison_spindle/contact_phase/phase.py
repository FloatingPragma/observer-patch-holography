"""Hand amplitude and squared losses with a free phase in each crossed gap."""

from dataclasses import dataclass

import numpy as np

from ...chime import ports
from ...unison_weave.law import PLUS, TEST
from .. import clock


def amplitude(rows, gaps):
    """Expand the perpendicular triplet at each gap. The doublet carries one total."""
    n = len(rows)
    triplet = np.tile(PLUS[:3], (n, 1, 1))
    doublet = np.tile(PLUS[3:], (n, 1))
    powers = np.zeros((1, len(gaps)+1), int)
    for i in range(len(gaps)):
        fixed = triplet@clock.AXIS
        triplet = np.concatenate((fixed, triplet-fixed), axis=1)
        powers = np.vstack((powers, powers))
        powers[len(powers)//2:, i] = 1
        if i+1 == len(gaps):
            break
        k = rows['port'][:, i]
        z = np.expm1(1j*rows['angle'][:, i])[:, None, None]
        gate = np.eye(3)+z*ports.P[k, :3, :3]
        triplet = triplet@gate.transpose(0, 2, 1)
        pair = np.eye(2)+z.conj()*ports.Q[k, 3:, 3:]
        doublet = (pair@doublet[:, :, None])[:, :, 0]
        if 'link' in rows.dtype.names:
            move = rows['at'] == i+1
            link = rows['link'][move]
            triplet[move] = triplet[move]@link[:, :3, :3].transpose(0, 2, 1)
            doublet[move] = (link[:, 3:, 3:]@doublet[move, :, None])[:, :, 0]
    analyzer = TEST[rows['home'] % 2].conj()
    low = np.einsum('ijk,ik->ij', triplet, analyzer[:, :3])
    high = (doublet*analyzer[:, 3:]).sum(axis=1)
    return np.column_stack((low, high)), np.vstack((powers, np.eye(len(gaps)+1, dtype=int)[-1]))


def design(rows, gaps):
    """One real cosine and sine for each distinct nonzero frequency up to reversal."""
    co, powers = amplitude(rows, gaps)
    terms = {}
    for i in range(len(powers)):
        for j in range(i):
            key = tuple(powers[i]-powers[j])
            terms[key] = terms.get(key, 0.)+2*co[:, i]*co[:, j].conj()
    frequencies = np.array(list(terms))
    values = np.column_stack(list(terms.values()))
    const = (abs(co)**2).sum(axis=1)
    return frequencies, np.column_stack((values.real, values.imag, const))


@dataclass
class Form:
    frequencies: np.ndarray
    gram: np.ndarray
    base: np.ndarray

    def feature(self, values):
        phase = np.asarray(values)@self.frequencies.T
        return np.concatenate((np.cos(phase), np.sin(phase), np.ones_like(phase[..., :1])), axis=-1)

    def loss(self, values):
        v = self.feature(values)
        return (v*(v@self.gram)).sum(axis=-1)

    def excess(self, values):
        return self.loss(values)-self.loss(self.base)


def nominal(arm, gaps):
    low, high = ((clock.LOW, clock.RHO*clock.LOW), (0., clock.LOW))[arm]
    return np.array([low if h == 0 else 0. for h in gaps]+[high])


def forms(rows, gaps):
    frequencies, features = design(rows, gaps)
    out = []
    for arm in (0, 1):
        residual = features.copy()
        residual[:, -1] -= rows['sign'][:, arm] > 0
        out.append(Form(frequencies, residual.T@residual, nominal(arm, gaps)))
    return out
