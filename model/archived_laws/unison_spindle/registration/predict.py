"""Predict charged arrivals with two phases learned solely on unit-load arrivals."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

from .. import clock_trial as trial, trial_booking as booking
from ..paired_signals import standalone
from . import calibrate, fresh, terminal

HERE = Path(__file__).parent
NEARBY = [(a*s, b*s) for s in (.005, .02, .08) for a in (-1, 0, 1)
          for b in (-1, 0, 1) if a or b]


def predict(data, angles, wait=None):
    """Use only the reset paths and measured controls. Omit the sign column."""
    low, high = angles
    k = np.arange(data['poly'].shape[1])
    age = data['age'] if wait is None else wait
    triplet = data['poly']@np.exp(-1j*low*k)
    doublet = data['high']*np.exp(-1j*high*age)
    return np.clip(abs(triplet+doublet)**2, 1.e-12, 1-1.e-12)


def masks(data, tags):
    wait, charge, steps = tags.T
    if np.any(charge == 0) or np.any(steps < 1):
        raise ValueError('only charged exchanges')
    return dict(all=steps >= 1, vacancy=charge == -1, double=charge == 1,
                first=data['write'] == 1, longer=data['age'] > 1, multiple=steps > 1,
                different_wait=data['age'] != wait)


def score(data, tags, bits, angles, control):
    wait = tags[:, 0]
    x, y = angles
    p = predict(data, angles)
    competitors = dict(stopped=predict(data, (0., 0.)), low_stopped=predict(data, (0., y)),
                       high_stopped=predict(data, (x, 0.)), other=predict(data, control),
                       wait=predict(data, angles, wait))

    def likelihood(prob):
        return np.where(bits, np.log(prob), np.log1p(-prob))

    groups = masks(data, tags)
    ref = likelihood(p)
    alternatives = {k:ref-likelihood(q) for k, q in competitors.items()}
    offsets = np.stack([likelihood(predict(data, (x+a, y+b)))-ref for a, b in NEARBY])
    results = {}
    for key, keep in groups.items():
        err = bits[keep].astype(float)-p[keep]
        spread = p[keep]*(1-p[keep])
        results[key] = dict(count=int(keep.sum()), error=float(err.sum()),
                            expected_square=float(spread.sum()), square=float(err@err),
                            log_advantage={k:float(v[keep].sum()) for k, v in alternatives.items()},
                            against_forecast=float(logsumexp(offsets[:, keep].sum(axis=1))
                                                   -np.log(len(offsets))))
    return results


def arbitrary_phase(data, bits, angles):
    """No clock input. A free high phase per sign and a common active low turn."""
    stationary = np.zeros(len(data))
    d = terminal.Panel(data['receiver'], data['age'], data['poly'],
                       np.zeros_like(data['poly']), data['high'], stationary)
    p = predict(data, angles)
    c = abs(d.doublet[:, None])
    zero = abs(d.fixed.sum(axis=1))[:, None]
    stopped = terminal.envelope(zero, 0., c, d.age[:, None]*terminal.EPS/4)
    test = terminal.evidence(p, stopped, bits).sum(axis=0)
    full = np.zeros(terminal.N)
    for start in range(0, len(d.home), 128):
        s = slice(start, start+128)
        k = np.arange(d.fixed.shape[1])
        centres = abs(np.fft.fft(d.fixed[s]*np.exp(-1j*terminal.RADIUS*k), n=terminal.N, axis=1))
        band = terminal.envelope(centres, 0., c[s], d.age[s, None]*terminal.RADIUS/4)
        full += terminal.evidence(p[s], band, bits[s]).sum(axis=0)
    return terminal.regions(test, full)


def compare(root):
    learnt = json.loads((HERE/'learned.json').read_bytes())
    books, pins = {}, {}
    for arm in fresh.ARMS:
        path = root/arm/'manifest.json'
        books[arm] = json.loads(path.read_bytes())
        pins[arm] = booking.digest(path)
    fresh.check(books)
    counts, records, routes = {}, [], []
    answers = {k:[] for k in books}
    for key in fresh.KEYS:
        info, tape, h = trial.read(root/'spindle', key, books['spindle'][key])
        _, _, other = trial.read(root/'loom', key, books['loom'][key])
        np.testing.assert_array_equal(h != 0, other != 0)
        data, tags = calibrate.records(info, tape, h)
        selected = tags[:, 1] != 0
        data = data[selected]
        counts[key] = len(data)
        records.append(data)
        routes.append(tags[selected])
        for name, response in [('spindle', h), ('loom', other)]:
            answers[name].append(response[data['write']-1, data['receiver']] > 0)

    data, tags = np.concatenate(records), np.concatenate(routes)
    result = {}
    for arm, other in [('spindle', 'loom'), ('loom', 'spindle')]:
        bits = np.concatenate(answers[arm])
        result[arm] = {}
        for fit in ('one', 'constant'):
            a, b = [v if fit == 'one' else v[fit] for v in (learnt[arm], learnt[other])]
            angles = a['angles'][:2]
            scores = score(data, tags, bits, angles, b['angles'][:2])
            result[arm][fit] = dict(groups=scores, low=arbitrary_phase(data, bits, angles))
    return dict(kernel=standalone.KERNEL, manifests=pins, counts=counts, **result)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    print(json.dumps(compare(parser.parse_args().root), indent=2, allow_nan=False))
