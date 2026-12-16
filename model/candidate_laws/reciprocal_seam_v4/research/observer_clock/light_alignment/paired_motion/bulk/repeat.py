"""Read the directions once per home, then specify a homogeneous comparison."""

from dataclasses import dataclass

import numpy as np

from .. import charge
from ..survey import dynamics


# Row basis. (h,l,r) registers (h,l) on one plane and (h,r) on the other.
BASIS = np.array([[np.sqrt(3), 1., 0.], [0., 1., -1.], [0., 1., 1.]])/2
Y = np.array([0., 1., 0.])
MIXED = np.array([2/np.sqrt(3), 1., 2.])


@dataclass(frozen=True)
class Pattern:
    directions: np.ndarray
    paths: np.ndarray
    rate: np.ndarray
    cost: float

    @property
    def steps(self):
        return self.directions @ BASIS

    @property
    def limit(self):
        return 6*self.rate.sum()

    @property
    def moment(self):
        tensor = self.steps.T @ (self.rate[:, None]*self.steps)
        np.testing.assert_allclose(tensor, np.eye(3)*tensor[0, 0], rtol=0, atol=1e-13)
        return tensor[0, 0]


def serial():
    """Follow the lower and the electric writes on a two-contact tree."""
    link = dynamics.Sector([(0, 1), (1, 2)], {0: 5, 1: 0, 2: 0}, [0, 0])
    arrival = link.words.index((0, 0, 5))
    if link.fluxes[arrival] != (3, 3) or link.electric[0] != 0:
        raise ValueError("Check whole transfer and electric sign")
    return float(link.electric[arrival])


def recover(data, optical):
    points = data.optics if optical else data.positions
    site = np.rint(points @ np.linalg.inv(BASIS)).astype(int)
    np.testing.assert_allclose(site @ BASIS, points, rtol=0, atol=1e-8)
    for side in range(2):
        names = data.terminals[:, side]
        planar = site[:, [0, 1+side]]
        pairs = np.unique(np.column_stack((names, planar)), axis=0)
        if len(pairs) != len(np.unique(names)) or len(pairs) != len(np.unique(planar, axis=0)):
            raise ValueError("A terminal needs more than a planar address")

    i, j = data.edges.T
    d = site[j]-site[i]
    rows = np.vstack((d, -d))
    start = np.r_[i, j]
    weight = np.tile(charge.rates(data, "relay"), 2)
    unit = dynamics.RATE*data.arrival**2
    paths = np.rint(weight/unit).astype(int)
    np.testing.assert_allclose(paths*unit, weight, atol=1e-13, rtol=0)
    kinds, index = np.unique(rows, axis=0, return_index=True)
    pattern = Pattern(kinds, paths[index], weight[index], serial())
    one = (kinds[:, 0] == 0) & (abs(kinds).sum(axis=1) == 1)
    if not np.array_equal(paths[index], np.where(one, 3, 1)):
        raise ValueError("Unexpected multiplicity")
    template = {tuple(d): k for d, k in zip(kinds, paths[index])}
    expected = {(0, a, b) for a in range(-1, 2) for b in range(-1, 2) if a or b}
    expected.update((s, -s*a, -s*b) for s in (-1, 1) for a in (0, 1) for b in (0, 1))
    if set(template) != expected or any(template[tuple(r)] != k for r, k in zip(rows, paths)):
        raise ValueError("Check the measured stencil")
    centres = np.flatnonzero(np.bincount(start) == len(kinds))
    if not len(centres) or len(np.unique(np.column_stack((start, rows)), axis=0)) != len(rows):
        raise ValueError("No complete star or repeated edge")
    lookup = set(map(tuple, site))
    possible = sum(tuple(p) in lookup for hop in kinds for p in site+hop)//2
    complete = np.isin(i, centres) & np.isin(j, centres)
    second = np.bincount(np.r_[i[complete], j[complete]], minlength=len(site))
    return pattern, dict(complete=len(centres), second=int(sum(second == len(kinds))),
                         present=len(i), possible=possible)


def symbol(pattern, momentum):
    """Directed kinetic work and its signed pitch derivative from the active steps."""
    phases = np.asarray(momentum) @ pattern.steps.T
    return (2*np.sin(phases/2)**2 @ pattern.rate,
            np.sin(phases) @ (pattern.rate[:, None]*pattern.steps))


def axes(data, optical, singles, flat=1., inclined=1.):
    """Impose a unit voltage gradient on each measured star with a fixed centre."""
    x = data.optics if optical else data.positions
    i, j = data.edges.T
    start = np.r_[i, j]
    d = x[np.r_[j, i]]-x[start]
    double = np.where(abs(d[:, 0]) < 1e-6, flat, inclined)
    paths = np.where(np.tile(data.count, 2) == 1, singles, double)
    tensor = np.zeros((len(x), 3, 3))
    np.add.at(tensor, start, paths[:, None, None]*d[:, None, :]*d[:, :, None])
    full = np.bincount(start) == 16
    complete = tensor[full]
    predicted = np.diag([6*inclined]+[singles+2*flat+inclined]*2)
    error = float(np.max(abs(complete-predicted)))
    if error > 1e-7:
        raise ValueError("Check geometry and voltage commands")
    values = np.linalg.eigvalsh(tensor)
    round_mask = np.ptp(values, axis=1) < 1e-7
    return dict(observed=np.diag(complete.mean(axis=0)).tolist(), error=error,
                isotropic=int(round_mask[full].sum()), other=int(round_mask[~full].sum()))
