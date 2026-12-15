"""Compare two orders of whole transfers with no contact between occupied banks."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import expm

from ...dynamics import RATE
from . import transport

SPOKES = "ABC"
HUB = "H"


def route():
    """Two-count bridge, ordered as occupied bank then vacancy. Equal paid prices."""
    h = RATE*np.array([[1., -1.], [-1., 1.]])
    u = expm(-2j*h)
    if np.linalg.norm(np.diag(u)) > 1e-12:
        raise ValueError("The bridge left part of the charge behind")
    return u[1, 0]


def ordered(full, axes):
    """Read the three incident occupations in port order."""
    return tuple(axis for axis, spoke in zip(axes, SPOKES, strict=True) if spoke in full)


def booking(full, spoke, axes):
    """Compare appending a crossing with the updated order, acting on column inputs."""
    before = ordered(full, axes)
    after = ordered(full ^ {spoke}, axes)
    word = (*reversed(before+(axes[SPOKES.index(spoke)],)), *after)
    # The first three slots are before, one is appended and up to three are after.
    # A crossing changes the length by one, so six slots suffice.
    return word+(transport.IDENTITY,)*(6-len(word))


@dataclass(frozen=True)
class Path:
    first: np.ndarray
    second: np.ndarray
    moved: bool

    def apply(self, x, y):
        """Columns keep each source's partner. Only local output ports change order."""
        if self.moved:
            return self.first @ y, self.second @ x
        return self.first @ x, self.second @ y


def follow(history, gates, axes):
    """The two entries track input factors for contraction. The controller reads fullness."""
    if len(axes) != 3:
        raise ValueError("Require three spoke settings")
    full = {"A": (0, gates[transport.IDENTITY]), "B": (1, gates[transport.IDENTITY])}
    step = route()
    for spoke in history:
        if spoke not in SPOKES or (spoke in full) == (HUB in full):
            raise ValueError("Not a single transfer into a vacancy")
        start, end = (spoke, HUB) if spoke in full else (HUB, spoke)
        word = booking(set(full), spoke, axes)
        index, u = full.pop(start)
        for turn in word:
            u = gates[turn] @ u
        full[end] = index, step*u
    if set(full) != {"A", "B"}:
        raise ValueError("Banks did not close")
    return Path(full["A"][1], full["B"][1], full["A"][0] == 1)


def compare(paths, x, y):
    """Interfere two histories. Keep both local output orders and both remote inputs."""
    cross, back = paths
    if not cross.moved or back.moved:
        raise ValueError("Require exchange against return")
    a, b = cross.apply(x, y)
    c, d = back.apply(x, y)
    # Sum on both remote indices before forming the 24 by 24 outgoing marginals.
    diag = a @ a.conj().T+c @ c.conj().T
    off = (a @ d.conj().T) @ (b @ c.conj().T)
    return tuple((diag+s*(off+off.conj().T))/4 for s in (1, -1))


def factor(rho):
    """A purification for all subsequent local readers."""
    values, vectors = np.linalg.eigh(rho)
    if values.min() < -1e-10 or abs(values.sum()-1) > 1e-10:
        raise ValueError("Invalid normalised output")
    return vectors*np.sqrt(values.clip(0.))
