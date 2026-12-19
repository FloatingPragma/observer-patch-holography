"""Surface readings at one receiver, with an explicit information cut."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix

from ...chime import sphere
from ...unison_loom.balance import ALPHA, H, S
from ...unison_loom.sweep import oriented
from ...unison_weave.continuity import endpoints

CUT = 24


@dataclass(frozen=True)
class Layout:
    k: np.ndarray
    corners: np.ndarray
    seams: np.ndarray
    groups: np.ndarray

    @property
    def noise(self):
        return ALPHA/S * np.sum(self.corners**2, axis=0)

    @property
    def sizes(self):
        return np.diff(np.r_[self.groups, len(self.k)])

    def by_group(self, values):
        return np.repeat(values, self.sizes)


def layout(info):
    """Orient the corner loops and orthogonalize meter noise within each group."""
    incidence, signs = oriented(info)
    c = csr_matrix(incidence)
    area = np.diag(abs(incidence).sum(axis=0)/6)
    values, v = eigh((c.T@c).toarray(), area)
    if abs(values[0]) > 1.e-9 or values[1] < 1.e-6:
        raise ValueError('expected one constant mode')
    freq, v = values[1:], v[:, 1:]
    groups = []
    i = 0
    while i < len(freq):
        j = i+1
        while j < len(freq) and freq[j]-freq[i] <= 1.e-7*freq[i]:
            j += 1
        u = v[:, i:j]
        v[:, i:j] = u@np.linalg.eigh(u.T@u)[1]
        groups.append(i)
        i = j
    k = np.sqrt(freq)
    return Layout(k, signs[:, None]*v, (c@v)/k, np.array(groups))


def transfers(info, span, basis):
    """Each signed change must agree at the two ends of its seam."""
    slots, sides = endpoints(info)
    code = sphere._codes(info).reshape(len(slots), -1, 3)[:, span].astype(int)
    delta = (code//3 % 3-code//27).transpose(1, 0, 2)*sides
    i, j = np.where(sides == -1)
    flux = np.empty((len(delta), len(i)))
    flux[:, slots[i, j]] = delta[:, i, j]
    np.testing.assert_array_equal(flux[:, slots], delta)
    return flux@basis.seams


def loops(rate, basis):
    return ((2*rate[:, :, 1]-3*rate[:, :, 3])/5)@basis.corners


@dataclass(frozen=True)
class Reports:
    basis: Layout
    initial: np.ndarray
    opening: np.ndarray
    closing: np.ndarray
    loop: np.ndarray
    drive: np.ndarray
    stiffness: np.ndarray


def prefix(info, tape, count=CUT):
    """Only copy the announced observations. Never include a terminal flag or duration."""
    if len(tape['rate']) < count or count < 9:
        raise ValueError('missing reports')
    basis = layout(info)
    span = slice(0, count)
    lo, hi = tape['lo'][span], tape['hi'][span]
    rate = tape['rate'][span]
    return Reports(basis, np.sqrt(S)*(lo[0]-hi[0])/2@basis.seams,
                   ((lo+hi)/2)@basis.seams, tape['close'][span]@basis.seams,
                   loops(rate, basis), transfers(info, span, basis),
                   ((2/3)*rate[:, :, 0]+1.5*rate[:, :, 2]).mean(axis=1)/5)


def smooth(raw):
    return np.convolve(np.pad(raw, 4, mode='edge'), np.ones(9)/9, 'valid')


def gain(data, stiffness):
    """Instrument the closing reading by the next opening, up to the last visible one."""
    w = (stiffness[:-1]+stiffness[1:])[:, None]*(H/2)*data.basis.k
    instrument = w*data.opening[1:]
    denominator = np.sum(w*data.closing[:-1]*instrument)
    if denominator == 0:
        return np.nan
    return float(np.sum(np.diff(data.loop, axis=0)*instrument)/denominator)
