"""A separate ordered process using local factors of Paired Seam.

The field must be diagonal on a link immediately before its exchange. This
holds on first use from a diagonal preparation if faces wait for their links.
On reuse it can be enforced by recording the field before the exchange.
"""

from dataclasses import dataclass

import numpy as np
from scipy.sparse.linalg import expm_multiply
from scipy.spatial.transform import Rotation

from ..cell import weights
from ..sector import Law
from .reader import fork_angle, visibility


@dataclass(frozen=True)
class Visit:
    left: int
    right: int
    pulse: float

    def __post_init__(self):
        if self.left == self.right or not np.isfinite(self.pulse) or self.pulse < 0:
            raise ValueError("Invalid contact")


def fork(middle):
    """Two routes from 0 to 12 on the same pentagon."""
    return (
        Visit(0, 16, 0.68), Visit(0, 4, 0.56), Visit(16, 12, middle),
        Visit(4, 8, 0.44), Visit(8, 12, 0.80),
    )


@dataclass(frozen=True)
class Isolated:
    home: int
    pulse: float


def align(homes, visits):
    """Pad only the shorter incoming history with isolated local clock pulses."""
    cumulative = dict.fromkeys(homes, 0.0)
    for visit in visits:
        x, y = visit.left, visit.right
        start = max(cumulative[x], cumulative[y])
        for home in (x, y):
            if cumulative[home] < start:
                yield Isolated(home, start - cumulative[home])
        yield visit
        cumulative[x] = cumulative[y] = start + visit.pulse


def transfer(homes, visits, sender, block, law=Law(), conversion=1.0):
    """First moments for a signed local source. No fermion or field state enters."""
    axis = np.array([conversion, 0.0, weights()[block][0]])
    result = {x: np.zeros((3, 3)) for x in homes}
    if sender not in result:
        raise ValueError("No such sender")
    result[sender] = np.eye(3)
    for visit in visits:
        if isinstance(visit, Isolated):
            turn = Rotation.from_rotvec(2 * visit.pulse * axis).as_matrix()
            result[visit.home] = turn @ result[visit.home]
            continue
        x, y, pulse = visit.left, visit.right, visit.pulse
        rotate = Rotation.from_rotvec(2 * pulse * axis).as_matrix()
        p = np.sin(law.hop * pulse) ** 2
        a, b = result[x], result[y]
        result[x] = rotate @ ((1 - p) * a + p * b)
        result[y] = rotate @ (p * a + (1 - p) * b)
    return result


def _pulse(panel, index, stop, vector):
    x, _, z = panel.operators(index)
    return expm_multiply(
        -1j * stop * (panel.conversion * x + panel.costs[index] * z), vector
    )


def amplitudes(panel, visits, sender, delay, *, record=False):
    """Two alternatives, initially empty and a neutral pair.

    Pairs of columns carry unnormalized amplitudes for each field record.
    Without recording, repeated links may carry coherence and the
    first-moment reduction can fail.
    """
    lookup = {owner: i for i, owner in enumerate(panel.layout.homes)}
    start = lookup[sender]
    inputs = np.zeros((panel.size, 2), complex)
    inputs[0, 0] = 1
    inputs[:, 1] = panel.creation[start] @ inputs[:, 0]
    state = _pulse(panel, start, delay, inputs)
    links = {frozenset(pair): i for i, pair in enumerate(panel.links)}
    used = set()
    for visit in visits:
        if isinstance(visit, Isolated):
            state = _pulse(panel, lookup[visit.home], visit.pulse, state)
            continue
        x, y = lookup[visit.left], lookup[visit.right]
        edge = links[frozenset((x, y))]
        used.add(edge)
        s = visit.pulse
        if record:
            # Keep each alternative. The other end sees the negative.
            field = panel.fields[:, edge]
            reports = []
            for value in np.unique(field):
                part = state * (field == value)[:, None]
                if np.any(part):
                    reports.append(part)
            state = np.hstack(reports)
        energy = panel.law.imbalance * np.sum(panel.stock[:, [x, y]]**2, axis=1) / 2
        energy += panel.law.electric * panel.fields[:, edge]**2 / 2
        state *= np.exp(-1j * s * energy[:, None])
        state = expm_multiply(-1j * s * panel.law.hop * panel.hops[edge], state)
        for home in (x, y):
            state = _pulse(panel, home, s, state)
        if panel.layout.ring and len(used) == len(links):
            state = expm_multiply(-1j * s * panel.magnetic, state)
            used.clear()
    return state


def counts(panel, visits, origin, owner, settings, *, record=False):
    """Half the difference in mean counts under the two sender choices."""
    site = panel.layout.homes.index(owner)
    table = np.empty((len(settings), len(settings)))
    for j, first in enumerate(settings):
        states = amplitudes(panel, visits, origin, first, record=record)
        for i, last in enumerate(settings):
            result = _pulse(panel, site, last, states)
            probabilities = (abs(result) ** 2).reshape(panel.size, -1, 2).sum(axis=1)
            if np.max(abs(probabilities.sum(axis=0) - 1)) > 1e-10:
                raise ArithmeticError("Loss of probability")
            empty, full = panel.z[:, site] @ probabilities
            table[i, j] = (full - empty) / 2
    return table


def path_delay(panel, middle, error=0.0):
    slots = (0, 0.21, 0.42)
    zero = counts(panel, (), 0, 0, slots)
    visits = fork(middle)
    received = counts(panel, visits, 0, 12, slots)
    arrival = visibility(zero, received, error)
    links = []
    for contact in visits:
        table = counts(panel, [contact], contact.left, contact.right, slots)
        links.append(visibility(zero, table, error).signal)
    return arrival, fork_angle(arrival, links)
