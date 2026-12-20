"""Spectral response of the hand to turns inside a pair of marked intervals."""

import json

import numpy as np

from ...unison_loom import reader
from .. import clock, clock_trial as trial
from ..registration import envelope, fresh, predict, replay, terminal

NATIVE = np.array([[clock.LOW, clock.RHO*clock.LOW], [0., clock.LOW]])
RATES = np.array([0., .5, 1., 1.5, 2.])


def calibration():
    frozen = json.loads((predict.HERE/'learned.json').read_bytes())
    return np.array([frozen[a]['constant']['angles'] for a in fresh.ARMS])


def windows(trips, fired):
    """Arrival and departure are local closes. The next opening starts the count."""
    sites = np.full(fired.shape[1], -1)
    marked = np.zeros_like(fired)
    for j, trip in enumerate(trips):
        for role, (site, start, end) in enumerate(trip.markers()):
            if sites[site] >= 0 or not 0 <= start < end < len(fired):
                raise ValueError('incompatible clock intervals')
            marked[start+1:end+1, site] = True
            sites[site] = 2*j+role
    return sites, marked


def assign(data, home, sites, marked):
    """Every turn of the incoming hand occurs at its opening address."""
    end = data['write']
    start = end-data['age']
    cumulative = np.vstack((np.zeros(len(sites), int), marked.cumsum(axis=0)))
    count = cumulative[end, home]-cumulative[start, home]
    active = count > 0
    selected = sites[home[active]]
    if np.any(selected < 0):
        raise ValueError('unknown hand origin')
    # The stopped control omits the marked turns. The deferred control
    # restores their total at the last opening before analysis.
    stopped = (~marked).astype(float)
    deferred = stopped.copy()
    deferred[end[active]-1, home[active]] += count[active]
    if np.any(count > data['age']):
        raise ValueError('extra hand turn')
    return active, selected, count, stopped, deferred


def coverage(trips, fired, selected, exposure):
    seen = np.bincount(selected, weights=exposure, minlength=2*len(trips))
    rows = []
    for i, trip in enumerate(trips):
        details = []
        for j, (site, start, end) in enumerate(trip.markers()):
            reads = np.flatnonzero(fired[:, site])
            covered = max(0, min(end, int(reads[-1]) if len(reads) else -1)-start)
            if seen[2*i+j] != covered:
                raise ValueError('unaccounted clock interval')
            details.append((end-start, covered, int(fired[start, site] and fired[end, site])))
        rows.append(details)
    return np.array(rows, dtype=int).reshape(-1, 2, 3)


def designs(info, contrast, fired, trips, learned):
    """Only controls, transfer words and the firing pattern enter this step."""
    if fired.dtype != bool:
        raise TypeError('withhold the detector signs')
    n = min(len(fired), terminal.WIDTH)
    mask = fired[:n]
    view = dict(info, passes=n)
    controls = contrast[:n]
    sites, marked = windows(trips, mask)
    ordinary = clock.design(view, controls, mask.astype(int))
    home, tags = trial.routes(view, reader.layout(view), ordinary, mask)
    active, ids, count, stopped, deferred = assign(ordinary, home, sites, marked)
    span = coverage(trips, mask, ids, count[active])
    forecasts = np.stack([predict.predict(ordinary[active], v) for v in learned], axis=1)
    # Independent pulse eigensystem, upper-end transaction words, earliest
    # disjoint contact order and native field step. Recompute just from the
    # difference of the openings to exclude the electric validation target.
    schedules = [stopped+r*marked for r in RATES]+[deferred]
    scale = np.repeat(np.stack(schedules, axis=2), len(NATIVE), axis=2)
    angles = np.tile(NATIVE, (len(schedules), 1))
    direct = replay.direct(view, dict(lo=controls, hi=np.zeros_like(controls)), angles,
                           scale=scale, all_signs=True)
    direct = direct.reshape(len(ordinary), len(schedules), len(NATIVE))
    columns = []
    error = 0.
    for j, pair in enumerate(NATIVE):
        part = clock.design(view, controls, mask.astype(int), window=(marked, *pair))
        np.testing.assert_array_equal(part['age'], count)
        np.testing.assert_array_equal(part['receiver'], ordinary['receiver'])
        np.testing.assert_array_equal(part['write'], ordinary['write'])
        for k, r in enumerate(RATES):
            p = abs(clock.amplitude(part, *(pair*r)))**2
            error = max(error, float(abs(p-direct[:, k, j]).max(initial=0.)))
        columns.append(envelope.settings(part[active]))
    # A pure doublet rotation commutes with every pulse and exchange.
    loom = abs(direct[:, 2, 1]-direct[:, -1, 1]).max(initial=0.)
    if not error < 1.e-7 or not loom < 1.e-10:
        raise ArithmeticError('inconsistent clock comparison')
    return dict(span=span, selected=ids, complete=count[active] == ordinary['age'][active],
                moved=tags[active, 2] > 0, age=ordinary['age'][active],
                exposure=count[active], forecast=forecasts, native=direct[active],
                spindle=columns[0], loom=columns[1]), (error, float(loom))


def answers(design, spindle, loom):
    """Match the withheld signs after the probabilities have been computed."""
    d = design['spindle']
    z = np.stack([s[d['write']-1, d['receiver']] for s in (spindle, loom)], axis=1)
    if not np.isin(z, [-1, 1]).all():
        raise ValueError('missing detector sign')
    return z > 0
