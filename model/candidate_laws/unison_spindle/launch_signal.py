"""Test remote detector predictions for two preparations of one survey coordinate."""
from itertools import product
import json

import numpy as np
from scipy.special import rel_entr

from ..chime import sphere
from ..unison_loom import reader
from . import clock, launch
from .clock import HERE


def mask(info):
    code = sphere._codes(info).reshape(len(info['faces']), -1, 3).astype(int)
    return (code//27 != code//3 % 3).any(axis=2).T


def predict(info, contrast, choice, force=1.):
    """Only appointments, recorded settings and load words enter prediction."""
    m = reader.layout(info)
    t = min(info['passes'], 24)
    ask = mask(info)
    external, d, e = launch.depth(m, choice)
    h = d[np.asarray(info['faces'])].min(axis=1)
    if contrast.shape != (min(info['passes'], clock.STOP), len(m.pair)):
        raise ValueError('wrong pulse prefix')
    rates, closes, moving, stopped = [], [], [], []
    for phases in choice['alternatives']:
        pulses = contrast.copy()
        pulses[0, choice['edges']] = phases*np.sqrt(12)
        forecast = reader.replay(info, dict(lo=pulses/2, hi=-pulses/2), ask, stop=t, force=force)
        rates.append(forecast['loop'])
        closes.append(forecast['electric'])
        if force == 1.:
            rows = clock.design(info, pulses, ask[:clock.STOP].astype(int))
            rows = rows[rows['write'] <= t]
            for w, out in ((clock.LOW, moving), (0., stopped)):
                p = np.zeros((t, m.n))
                p[ask[:t]] = clock.chance(rows, w, w*clock.RHO)
                out.append(p)
    return dict(loop=np.stack(rates), close=np.stack(closes), plus=np.array(moving),
                stopped=np.array(stopped), ask=ask[:t], outside=external, d=d, e=e, h=h)


def normal(y, means, actual):
    delta = means[actual]-means[1-actual]
    return dict(count=int(y.size), gain=float(np.sum(delta*(y-means.mean(axis=0)))/3),
                expected=float(np.sum(delta**2)/6), chi2=float(np.sum((y-means[actual])**2)/3))


def binary(plus, means, actual):
    p, q = means[[actual, 1-actual]]
    value = np.where(plus, p, 1-p)
    control = np.where(plus, q, 1-q)
    return dict(count=len(p), gain=float(np.log(value/control).sum()),
                expected=float(np.sum(rel_entr(p, q)+rel_entr(1-p, 1-q))))


def witnesses(info, forecast):
    t, n = forecast['ask'].shape
    home = np.full((t, len(forecast['d'])), -1)
    for i in reversed(range(n)):
        if forecast['h'][i] >= 2:
            home[np.ix_(forecast['ask'][:, i], info['faces'][i])] = i
    return home


def controls(forecast, off):
    d, e = forecast['d'], forecast['e']
    def gap(y, use):
        return float(np.max(np.abs(y[0][use]-y[1][use]), initial=0))
    before = np.arange(len(forecast['ask']))[:, None] < d
    checks = dict(early=gap(forecast['loop'], before),
                  early_close=gap(forecast['close'], np.arange(len(before))[:, None] < e),
                  no_force=gap(off['loop'], np.s_[:, d > 0]), no_force_close=gap(off['close'], ...))
    if max(checks.values()) > 1.e-10:
        raise ValueError('unexpected signal outside support')
    return checks


def evaluate(info, tape, signs, count, choice):
    contrast = tape['lo'][:clock.STOP]-tape['hi'][:clock.STOP]
    forecast = predict(info, contrast, choice)
    off = predict(info, contrast, choice, force=0.)
    checks = controls(forecast, off)
    d, e, h = (forecast[k] for k in ('d', 'e', 'h'))
    t = len(forecast['ask'])
    active = signs[:t] != 0
    if not np.array_equal(active, forecast['ask']):
        raise ValueError('inconsistent read times')
    actual = launch.identify(choice, contrast[0])
    rate = tape['rate'][:t]
    mu = forecast['loop']
    far = d >= 2
    readings = rate[:, far]
    ordered = mu[[actual, 1-actual]][:, :, far]
    hand = active & (h >= 2)
    home = witnesses(info, forecast)
    co = home >= 0
    angles = (forecast['plus'][:, hand], forecast['stopped'][:, hand])
    panels = dict(loop=normal(readings, ordered, 0),
                  close=normal(tape['close'][:t, e >= 2], forecast['close'][:, :, e >= 2], actual),
                  paired=normal(rate[co], mu[:, co], actual),
                  hand=binary(signs[:t][hand] > 0, angles[0], actual),
                  external=normal(rate[0, forecast['outside']], mu[:, 0, forecast['outside']], actual))
    panels['running'] = binary(signs[:t][hand] > 0, np.stack([a[actual] for a in angles]), 0)
    mid = ordered.mean(axis=0)
    signal = (ordered[0]-ordered[1])/2
    for k, value in (('advanced', signal[2:]), ('delayed', signal[:-2])):
        rival = mid[1:-1]+value
        panels[k] = normal(readings[1:-1], np.stack((ordered[0, 1:-1], rival)), 0)
    by_shell = {str(j): normal(rate[:, d == j], mu[:, :, d == j], actual)
                for j in range(2, max(d)+1)}
    sample = None
    if co.any():
        # Largest predicted branch separation, independent of the answers.
        size = ((mu[0]-mu[1])**2).sum(axis=-1)
        a, b = np.unravel_index(np.argmax(np.where(co, size, -1.)), co.shape)
        witness = home[a, b]
        sample = dict(home=int(witness), corner=int(b), distance=int(d[b]), write=int(a+1),
                      measured=rate[a, b].tolist(), means=mu[:, a, b].tolist(),
                      sign=int(signs[a, witness]), plus=forecast['plus'][:, a, witness].tolist())
    design = {k: choice[k].tolist() for k in ('edges', 'x', 'order', 'prior', 'alternatives')}
    return dict(packed=count, launch=choice['corner'], **design, actual=actual, writes=t,
                checks=checks, panels=panels, shells=by_shell, example=sample)


def randomization(rows, panel):
    """Condition on all retained settings including x, the words, and the answers."""
    prior = np.array([v['prior'][v['actual']] for v in rows])
    gain = np.array([v['panels'][panel]['gain'] for v in rows])
    same = np.asarray(list(product((True, False), repeat=len(gain))))
    weights = np.prod(np.where(same, prior, 1-prior), axis=1)
    lose = (~same) @ gain
    if not np.isclose(weights.sum(), 1.):
        raise ArithmeticError("wrong conditional weights")
    return dict(tail=float(weights[lose <= 1.e-10].sum()), all_actual=float(prior.prod()),
                calls=int(np.sum(gain > 0)), correct_with_prior=int(np.sum(gain+np.log(prior/(1-prior)) > 0)))


def report():
    results = {key: evaluate(*data) for key, *data in launch.design()}
    rows = list(results.values())
    tests = {k: randomization(rows, k) for k in ('loop', 'close', 'paired', 'hand', 'external')}
    totals = {k: {j: sum(v['panels'][k][j] for v in rows) for j in panel}
              for k, panel in rows[0]['panels'].items()}
    return dict(spheres=results, randomization=tests, totals=totals)


if __name__ == '__main__':
    out = report()
    (HERE/'launch_signal.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    print(out['totals'])
    print(out['randomization'])
