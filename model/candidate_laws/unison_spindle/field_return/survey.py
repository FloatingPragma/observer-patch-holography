"""Launches from opening reports, complete electric circuits and conditional returns."""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from ...chime import ports, sphere
from ...unison_loom import balance, reader
from ..field_forecast import meters, signs
from ..two_readings import allocation

BLIND = 11
FULL = 24


@dataclass(frozen=True)
class Receiver:
    corners: np.ndarray
    circulation: np.ndarray
    force: np.ndarray
    closest: int

    @classmethod
    def select(cls, c, r, distance, incidence):
        rings = c[r]
        if (incidence@rings.T).any():
            raise ValueError('incomplete circuit')
        basis = np.linalg.solve(np.linalg.cholesky(rings@rings.T), rings)
        force = -2*rings/abs(rings).sum(axis=1, keepdims=True)
        return cls(r, basis, force, int(distance[rings.any(axis=0)].min()))

    def read(self, series):
        loops, electric = series
        return dict(loop=loops[:, self.corners].reshape(len(loops), -1),
                    electric=electric@self.circulation.T)


class Placement:
    """A fixed survey. The receiving homes may share contacts within one group."""

    def __init__(self, info):
        chart = meters.Chart.from_report(info)
        c = chart.turn
        self.faces = np.asarray(info['faces'])
        self.sources = signs.Design.from_chart(chart, 3).sources
        x = np.flatnonzero(c[:, self.sources].any(axis=1))
        incidence = balance.design(info)[0]
        np.testing.assert_array_equal(balance.loops(info, incidence), c.T)
        pairs = np.nonzero(c.T)[1].reshape(-1, 2)
        graph = csr_matrix(abs(c@c.T))
        distance = shortest_path(graph, indices=x, unweighted=True).min(axis=0)
        edge = distance[pairs].min(axis=1)
        self.at = {d: Receiver.select(c, np.flatnonzero(distance == d), edge, incidence)
                   for d in (0, 2, 3)}
        if (len(self.sources) != 91 or [len(self.at[i].corners) for i in self.at] != [48, 42, 22]
                or [self.at[i].closest for i in self.at] != [0, 1, 2]):
            raise ValueError('wrong placement')
        available = np.ones(len(self.faces), bool)
        self.stations = {}
        for d in (0, 3, 2):
            here = np.isin(self.faces, self.at[d].corners).any(axis=1)
            self.stations[str(d)] = np.flatnonzero(here & available)
            available &= ~here

    def addresses(self):
        return dict(sources=self.sources.tolist(),
                    stations={k: v.tolist() for k, v in self.stations.items()},
                    corners={str(k): r.corners.tolist() for k, r in self.at.items()},
                    closest={str(k): r.closest for k, r in self.at.items()})


def orientations(z, even, sources):
    """The two alternative launches in canonical order, and the withheld sign."""
    selected = sources[even[sources]]
    if not len(selected):
        return None
    other = z.copy()
    other[selected] *= -1
    return (z, other, 1) if z[selected[0]] > 0 else (other, z, -1)


def expected_gains(grid, first_words):
    """Forecast later gains by linear averaging at the fixed appointments."""
    if first_words.shape != (grid.n, 3):
        raise ValueError('only the first three appointments')
    words = first_words.astype(int)
    lower = words[grid.pair[:, 0], grid.slot[:, 0]]
    forecast = np.zeros((BLIND, len(grid.pair)))
    forecast[0] = lower//3 % 3-lower//27
    loads = (words[:, 2]//3 % 3).astype(float)
    for row in forecast[1:]:
        for edges in grid.visits:
            i, j = grid.pair[edges].T
            row[edges] = (loads[j]-loads[i])/2
            loads[i] += row[edges]
            loads[j] -= row[edges]
    return forecast


def predict(grid, launch, drive):
    """A prediction on the disclosed settings. No meter outcomes enter here."""
    link = reader.pulses(ports.H[grid.port], launch)
    electric = np.zeros_like(link)
    field = np.empty((len(drive), grid.corners, 4))
    closes = np.empty_like(drive, dtype=float)
    for t, gain in enumerate(drive):
        field[t], gradient = reader.loops_and_gradient(grid, link)
        electric += gain[:, None, None]*reader.Y-reader.H*gradient
        closes[t] = electric[:, :3, :3].trace(axis1=1, axis2=2).imag
        if t+1 < len(drive):
            link = link@reader.drift(electric)
    return field, closes


def measured(tape, length):
    close = tape['close'][:length]
    following = (tape['lo'][1:length+1]+tape['hi'][1:length+1])/2
    return tape['rate'][:length], (close+following)/2


def first_survey(placement, info, tape):
    if not np.array_equal(placement.faces, info['faces']):
        raise ValueError('different survey')
    grid = reader.layout(info)
    z, even = signs.first(info, tape)
    options = orientations(z, even, placement.sources)
    if options is None:
        return None
    plus, minus, answer = options
    first = sphere._codes(info).reshape(grid.n, -1, 3)[:, 0]
    forecast = expected_gains(grid, first)
    return grid, answer, predict(grid, plus, forecast), predict(grid, minus, forecast)


def conditional(placement, grid, info, tape):
    """Reconstruct the native response and the stated fixed-drive comparisons."""
    gains = allocation.appointments(info, tape, grid)[-1][:FULL]
    z, even = signs.first(info, tape)
    plus, minus, sign = orientations(z, even, placement.sources)
    opposite = minus if sign == 1 else plus
    actual = predict(grid, z, gains)
    other = predict(grid, opposite, gains)
    nominal = placement.at[0].read(actual)
    result = {}
    for d in (2, 3):
        receiver = placement.at[d]
        diff = (actual[0][:, receiver.corners]-other[0][:, receiver.corners])/2
        kick = (diff[:, :, 1::2]@np.array([.4, -.6]))@receiver.force
        if np.max(abs(kick[:d])) > 1.e-11:
            raise ValueError('premature outward contribution')
        absent = gains-kick
        late = absent.copy()
        late[1:] += kick[:-1]
        null, shifted = [placement.at[0].read(predict(grid, z, drive))
                         for drive in (absent, late)]
        for key, before in [('loop', 2*d), ('electric', 2*d-1)]:
            for check in (null, shifted):
                np.testing.assert_allclose(check[key][:before], nominal[key][:before],
                                           rtol=0., atol=1.e-11)
        result[d] = (receiver.read(actual), receiver.read(other), null, shifted)
    return nominal, result
