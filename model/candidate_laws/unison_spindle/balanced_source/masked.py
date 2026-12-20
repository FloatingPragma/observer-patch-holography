"""Can a single delivery supply the forecasts, with both source loads masked?"""

from typing import NamedTuple

import numpy as np

from ...chime import ports
from ...unison_loom import connection, reader
from .. import overlap_clock
from . import predict


class Settings(NamedTuple):
    chart: dict
    initial: np.ndarray
    contrasts: np.ndarray
    sites: tuple


def disclose(info, tape, sites):
    chart = {k: info[k] for k in ('partners', 'neighbors', 'ballots', 'level', 'faces')}
    initial = np.array(info['initial_loads'])
    initial[list(sites)] = -1
    contrast = tape['lo'][:predict.WINDOW]-tape['hi'][:predict.WINDOW]
    return Settings(chart, initial, contrast, sites)


def decode(settings, proposal):
    """Finite conditional means only. All outcomes come from the Collider."""
    chart, initial, contrast, sites = settings
    if not np.all(initial[list(sites)] == -1) or proposal not in ('11', '02', '20'):
        raise ValueError('unmasked site or invalid proposal')
    mesh = connection.Mesh(chart)
    grid = reader.layout(chart)
    np.testing.assert_array_equal(grid.pair, mesh.ends)
    load = initial.copy()
    load[list(sites)] = list(map(int, proposal))
    left, right = grid.pair.T
    count, edges = contrast.shape
    electric = np.zeros((edges, 5, 5), complex)
    links = np.empty((count, *electric.shape), complex)
    rate = np.empty((count, grid.corners, 4))
    close = np.empty_like(contrast)
    swap = np.zeros_like(contrast, bool)
    ask = np.zeros((count, grid.n), bool)
    u = reader.pulses(ports.H[grid.port], contrast[0]/np.sqrt(12))
    for t, delta in enumerate(contrast):
        links[t] = u
        flux = np.empty(edges, int)
        for group in grid.visits:
            i, j = left[group], right[group]
            total = load[i]+load[j]
            lower = (total+(delta[group] > 0))//2
            diff = lower-load[i]
            flux[group] = diff
            ask[t, i] |= diff != 0
            ask[t, j] |= diff != 0
            swap[t, group] = (total % 2 == 1) & (diff != 0)
            load[i], load[j] = lower, total-lower
        loops, gradient = mesh.evaluate(u)
        rate[t] = connection.channels(loops)
        u, electric = mesh.step(u, electric, flux, gradient)
        close[t] = connection.central(electric)
    low, high = predict.ANGLES.T[:, :, None, None]*np.ones_like(ask)
    hands = overlap_clock.propagate(grid, ask, links, swap, contrast, low, high)
    return dict(ask=ask, close=close, rate=rate, hands=hands)


def check(decoded, models):
    error = 0.
    for name, result in models.items():
        prediction = decoded[name]
        np.testing.assert_array_equal(prediction['ask'], result.ask)
        for key in ('close', 'rate', 'hands'):
            forecast = result.hands[0] if key == 'hands' else getattr(result, key)
            error = max(error, float(abs(forecast-prediction[key]).max()))
    if not error <= 1.e-8:
        raise ArithmeticError('a source forecast requires information outside the settings')
    return error


def classify(settings, decoded, answers):
    """Rank the three candidates from outside answers. No booking index or source label."""
    grid = reader.layout(settings.chart)
    sites = list(settings.sites)
    faces = np.asarray(settings.chart['faces'])[sites]
    keep = dict(close=~np.isin(grid.pair, sites).any(axis=1),
                rate=~np.isin(np.arange(grid.corners), faces))
    tape, spindle, loom = answers
    active = decoded['11']['ask']
    far = ~np.isin(np.nonzero(active)[1], sites)
    n = len(active)
    scores = {}
    for name, response in decoded.items():
        np.testing.assert_array_equal(response['ask'], active)
        row = {}
        for kind, selected in keep.items():
            residual = tape[kind][:n, selected]-response[kind][:, selected]
            row[kind] = -float(np.sum(residual**2))/6
        for j, (kind, signs) in enumerate([('spindle', spindle), ('loom', loom)]):
            bits = signs[:n][active][far]
            if not np.all(abs(bits) == 1):
                raise ValueError('missing sign')
            p = response['hands'][j, far]
            row[kind] = float(np.log(np.where(bits > 0, p, 1-p)).sum())
        scores[name] = row
    return scores
