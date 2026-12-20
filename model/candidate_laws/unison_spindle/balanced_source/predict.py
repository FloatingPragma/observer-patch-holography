"""Conditional predictions from delivered opening contrasts and transaction words."""

from typing import NamedTuple

import numpy as np

from ...chime import sphere
from ...unison_loom import connection, reader
from .. import clock, overlap_clock
from ..registration import replay

WINDOW = 24
ANGLES = np.array([[clock.LOW, clock.LOW*clock.RHO], [0., clock.LOW]])


class Forecast(NamedTuple):
    grid: reader.Layout
    contrast: np.ndarray
    ask: np.ndarray
    moving: np.ndarray
    power: np.ndarray
    links: np.ndarray
    close: np.ndarray
    rate: np.ndarray
    hands: np.ndarray
    errors: dict


def check_field(info, grid, words, prediction):
    """Use the other endpoint, eigensystem drift and cyclic gradient."""
    mesh = connection.Mesh(info)
    np.testing.assert_array_equal(grid.pair, mesh.ends)
    upper = words[grid.pair[:, 1], :, grid.slot[:, 1]].T
    electric = np.zeros_like(prediction['U'][0])
    links = prediction['U'][0]
    error = 0.
    for t, code in enumerate(upper):
        loops, gradient = mesh.evaluate(links)
        flux = code//27-code//3 % 3
        links, electric = mesh.step(links, electric, flux, gradient)
        error = max(error, float(abs(connection.channels(loops)-prediction['loop'][t]).max()),
                    float(abs(connection.central(electric)-prediction['electric'][t]).max()))
    return error


def forecast(info, tape):
    """The measured averages, loop outcomes, closings and signs are withheld."""
    grid = reader.layout(info)
    n = min(info['passes'], WINDOW)
    contrast = tape['lo'][:n]-tape['hi'][:n]
    words = sphere._codes(info).reshape(grid.n, -1, 3)[:, :n].astype(int)
    ask = (words//27 != words//3 % 3).any(axis=-1).T
    settings = {'lo': contrast/2, 'hi': -contrast/2}
    result = reader.replay(info, settings, ask, report=True, stop=n)
    lower = words[grid.pair[:, 0], :, grid.slot[:, 0]].T
    swap = (lower//27 != lower//3 % 3) & ((lower//27+lower//9 % 3) % 2 == 1)
    incident = np.zeros((grid.n, len(grid.pair)), bool)
    incident[grid.pair.T, np.arange(len(grid.pair))] = True
    moving = (swap.astype(int)@incident.T) > 0
    if np.any(moving & ~ask):
        raise ValueError('missing read at a crossing')
    close = result['electric']
    impulse = np.diff(close, axis=0, prepend=np.zeros_like(close[:1]))
    power = impulse**2@incident.T
    endpoint = np.exp(-power/48)
    lag = np.vstack([np.ones_like(power[:1]), endpoint[:-1]])
    durations = np.repeat([np.ones_like(power), lag, endpoint], 2, axis=0)
    angles = np.tile(ANGLES, (3, 1))
    low, high = angles.T[:, :, None, None]*durations
    hands = overlap_clock.propagate(grid, ask, result['U'], swap, contrast, low, high)
    # The second hand implementation reads up to 48 reports. Restrict its
    # input explicitly to the declared window.
    prefix = dict(info, passes=n)
    direct = replay.direct(prefix, settings, angles, scale=durations.transpose(1, 2, 0),
                           all_signs=True)
    errors = dict(field=check_field(info, grid, words, result),
                  hand=float(abs(hands-direct.T).max()),
                  loom=float(abs(hands[1]-result['prob'][ask]).max()))
    if not all(v <= 1.e-8 for v in errors.values()):
        raise ArithmeticError(errors)
    return Forecast(grid, contrast, ask, moving, power, result['U'], close, result['loop'],
                    hands.reshape(3, 2, -1), errors)


def restore(info, changed, ordinary):
    """Keep the changed settings and replace just the carry at actual swaps."""
    grid = changed.grid
    n = len(changed.ask)
    words = sphere._codes(info).reshape(grid.n, -1, 3).astype(int)
    lower = words[grid.pair[:, 0], :n, grid.slot[:, 0]].T
    swap = (lower//27 != lower//3 % 3) & ((lower//27+lower//9 % 3) % 2 == 1)
    low, high = ANGLES.T[:, :, None, None]*np.ones_like(changed.power)
    return overlap_clock.propagate(grid, changed.ask, ordinary.links, swap,
                                   changed.contrast, low, high)


def complex_pair(rates):
    return rates[..., ::2]+1j*rates[..., 1::2]


def rotation(grid, edge, gain):
    """Oriented multipliers for the triplet and doublet traces on report two."""
    direction = np.zeros(grid.corners, int)
    for corners, ids, backward in grid.rings:
        direction[corners] = ((ids == edge)*np.where(backward, -1, 1)).sum(axis=1)
    if np.count_nonzero(direction) != 2:
        raise ValueError('expected two incident rings')
    return np.exp(1j*gain*direction[:, None]*np.array([1/9, -1/6]))
