"""First-report predictions. Supply neither later transactions nor detector answers."""

from typing import NamedTuple

import numpy as np

from ...chime import ports, sphere
from ...unison.candidate import appointments
from ...unison_loom import connection, reader
from ..surface_memory import mirror
from . import panel

LAGS = 14
CHANNELS = ('ring', 'electric')


class Trial(NamedTuple):
    ids: np.ndarray
    contrasts: np.ndarray
    reports: dict
    distance: dict
    check: float


def regions(grid, geometry, ids):
    """Report distance from the changed contacts, in corner adjacencies."""
    corners = np.nonzero(geometry.incidence)[1].reshape(-1, 2)
    selected = corners[ids].ravel()
    ring = geometry.distance[selected].min(axis=0).astype(int)
    electric = ring[corners].min(axis=1)+1
    electric[ids] = 0

    # A second construction spreads support using the recorder's incidence lists.
    reached = np.zeros(len(grid.pair), bool)
    reached[ids] = True
    for t in range(int(electric.max())+1):
        np.testing.assert_array_equal(reached, electric <= t)
        active = np.zeros(grid.corners, bool)
        for labels, edges, _ in grid.rings:
            active[labels] = reached[edges].any(axis=1)
        np.testing.assert_array_equal(active, ring <= t)
        for labels, edges, _ in grid.rings:
            reached[edges[active[labels]]] = True
    return dict(ring=ring, electric=electric)


def expected(grid, first):
    """Affine mean recursion under fair future splits, before stopping."""
    drives = np.empty((LAGS, len(grid.pair)))
    drives[0] = mirror.gains(grid, first[:, None])[0]
    loads = (first[:, 2]//3 % 3).astype(float)
    for row in drives[1:]:
        for edges in grid.visits:
            i, j = grid.pair[edges].T
            row[edges] = (loads[j]-loads[i])/2
            loads[i] = loads[j] = (loads[i]+loads[j])/2
    return drives


def other_drive(info, first, contrasts):
    visits, order, index, _, _ = appointments(info)
    for contrast in contrasts:
        winner = (contrast[index] > 0).astype(np.uint8)
        for reverse in (False, True):
            schedule = sphere._layers(order, visits, reverse)
            words = sphere._pass(np.array(info['initial_loads']), schedule, winner)
            np.testing.assert_array_equal(words, first)
    rows = np.zeros((LAGS, len(order)))
    loads = (first[:, 2]//3 % 3).astype(float)
    for k, (i, j) in enumerate(order):
        w = int(first[i, visits[i].index(j)])
        rows[0, index[k]] = w//3 % 3-w//27
    for row in rows[1:]:
        for k, (i, j) in enumerate(order):
            avg = (loads[i]+loads[j])/2
            row[index[k]] = avg-loads[i]
            loads[i] = loads[j] = avg
    return rows


def alternate(grid, contrast, drive):
    """Polynomial port, prefix products and Taylor drift as an independent check."""
    c = np.expm1(1j*contrast[:, None, None]/np.sqrt(12))
    link = np.eye(5)+c*ports.P[grid.port]+c.conj()*ports.Q[grid.port]
    field = np.zeros_like(link)
    _, gradient = reader.loops_and_gradient(grid, link)
    rings, close = [], []
    for gain in drive:
        field += gain[:, None, None]*reader.Y-reader.H*gradient
        close.append(field[:, :3, :3].trace(axis1=1, axis2=2).imag)
        link = link@reader.drift(field)
        loop, gradient = reader.loops_and_gradient(grid, link)
        rings.append(loop)
    return dict(ring=np.array(rings), electric=np.array(close)[..., None])


def predict(grid, mesh, contrasts, drive, distance):
    """Two rows per forecast, ordered by the negative and positive hidden signs."""
    records = {k: [] for k in CHANNELS}
    error = 0.
    for contrast in contrasts:
        means = mirror.field_means(grid, mesh, contrast, [], drive[None])
        reference = alternate(grid, contrast, drive)
        for name, result in zip(CHANNELS, means, strict=True):
            records[name].append(result[0])
            error = max(error, float(abs(result[0]-reference[name]).max()))
    for name in CHANNELS:
        v = records[name] = np.stack(records[name])
        early = np.arange(1, len(drive)+1)[:, None] < distance[name]
        np.testing.assert_allclose(v[0, early], v[1, early], rtol=0., atol=1.e-10)
    if not error <= 1.e-8:
        raise ArithmeticError('incompatible field forecasts')
    return records, error


def prepare(info, grid, geometry, mesh, first, contrast):
    if first.shape != (grid.n, 3) or contrast.shape != (len(grid.pair),):
        raise ValueError('first report required')
    ids = panel.select(grid, geometry, first)
    if not len(ids):
        return None
    if np.any(contrast == 0):
        raise ValueError('unresolved comparator')
    signs = np.sign(contrast[ids])
    pair = np.stack((contrast, contrast))
    pair[:, ids] = np.array([[-1], [1]])*(signs[0]*contrast[ids])
    drive = expected(grid, first)
    np.testing.assert_allclose(drive, other_drive(info, first, pair), rtol=0., atol=1.e-13)
    distance = regions(grid, geometry, ids)
    predictions, error = predict(grid, mesh, pair, drive, distance)
    return Trial(ids, pair, predictions, distance, error)


def magnitude_error(trial, disclosed):
    """The second unknown drive is central. It can change phase at report three."""
    def radial(ring):
        return np.hypot(ring[..., ::2], ring[..., 1::2])
    n = min(2, disclosed['ring'].shape[1])
    err = float(abs(radial(disclosed['ring'][:, :n])
                    -radial(trial.reports['ring'][:, :n])).max())
    if not err <= 1.e-9:
        raise ArithmeticError('magnitude depends on the next transfer')
    return err
