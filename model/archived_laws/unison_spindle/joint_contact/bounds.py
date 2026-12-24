"""Bound the common opening angle on the whole real axis from delivered signs."""

import json

import numpy as np

from . import panel, response

LEARNED = panel.HERE.parent/'registration'/'learned.json'
RISK = 1.e-5
TOL = 1.e-7
LIMIT = np.sqrt(.5*np.log(1/RISK))
TWO = np.sqrt(.5*np.log(2/RISK))
FAR = 64
DEPTH = 6


def calibration():
    estimates = json.loads(LEARNED.read_bytes())
    return {name: estimates[name]['constant']['angles'] for name in ('spindle', 'loom')}


def direction(target, offset, columns):
    """Select weights before using signs. Near zero, use a powerless test."""
    x = target-offset
    w = x-columns@np.linalg.lstsq(columns, x, rcond=None)[0]
    return w/max(1.e-12, np.linalg.norm(w))


def periodic(model, target, bits, kind):
    """Permit both phases to vary over the whole torus, even in the far limit."""
    a, b, c = model.components(kind)
    offset = abs(a)**2+abs(b)**2+abs(c)**2
    terms = 2*np.column_stack((a.conj()*b, a.conj()*c, b.conj()*c))
    w = direction(target, offset, np.column_stack((terms.real, terms.imag)))
    allowance = 0.
    if kind == 'fast':
        z = abs(model.z)*model.coupled
        allowance = abs(w)@(z*np.sqrt(.24)*(2+z))/FAR
    radius = abs(w@terms).sum()+allowance+abs(w).sum()*TOL
    return dict(bound=float(radius), margin=(w@(bits-offset[:, None])-radius).tolist())


def family(model, x):
    """The constant and complex coefficient of exp(-iy) for a fixed x."""
    a, b = model.triplet(x), model.high
    return abs(a)**2+abs(b)**2, 2*a.conj()*b


def margin(target, bits, left, mid, right, width):
    """Excess above the endpoint support plus the interpolation allowance."""
    offset, term = mid
    w = direction(target, offset, np.column_stack((term.real, term.imag)))
    endpoint = max(w@a+abs(w@b) for a, b in (left, right))
    return w@bits-endpoint-abs(w).sum()*(TOL+width**2/8)


def ranges(intervals):
    """Join adjacent closed intervals, preserving isolated alternatives."""
    result = []
    for a, b in intervals:
        if result and result[-1][1] == a:
            result[-1][1] = b
        else:
            result.append([a, b])
    return result


def cover(model, target, bits):
    """One deterministic path of at most DEPTH tests contains each true x."""
    width = .5
    # ARM counts are fixed by the panel. Keep separate paths and decisions.
    mask = np.ones(bits.shape[1], dtype=bool)
    pending = [(width*k, mask) for k in range(-2*FAR, 2*FAR)]
    history = []
    for depth in range(DEPTH):
        retained = []
        last, right = None, None
        for a, active in pending:
            b = a+width
            left = right if last == a else family(model, a)
            mid = family(model, a+width/2)
            right = family(model, b)
            last = b
            score = margin(target, bits, left, mid, right, width)
            if not np.isfinite(score).all():
                raise ArithmeticError('invalid support bound')
            keep = active & (score <= LIMIT)
            if keep.any():
                retained.append((a, keep))
        history.append([sum(int(k[j]) for _, k in retained) for j in range(len(mask))])
        if depth+1 < DEPTH:
            width /= 2
            pending = [(a+delta, k) for a, k in retained for delta in (0, width)]
    spans = [ranges((a, a+width) for a, k in retained if k[j]) for j in range(len(mask))]
    return spans, history


def separated(model, x, y):
    a, b, c = model.components('split')
    return abs(a+b*np.exp(-1j*x)+c*np.exp(-1j*y))**2


def forecast_check(bits, prob, stopped, contrast):
    result = []
    for vector in (np.ones(len(prob)), prob-stopped, contrast):
        w = vector/max(np.linalg.norm(vector), 1.e-12)
        result.append(float(max(0., abs(w@(bits-prob))-TOL*abs(w).sum())))
    return result


def measure(data):
    model = response.Response(data)
    learned = calibration()
    p = model.probability(*learned['spindle'])
    separate = separated(model, *learned['spindle'])
    loom = separated(model, *learned['loom'])
    stopped = separated(model, 0., 0.)
    bits = data['answer'].astype(float)
    tests = {kind: periodic(model, p, bits, kind) for kind in ('split', 'after', 'fast')}
    spans, counts = cover(model, p, bits)
    answers = {}
    for j, (name, forecast) in enumerate(zip(panel.ARMS, (p, separate, loom), strict=True)):
        checks = forecast_check(bits[:, j], forecast, stopped, p-separate)
        answers[name] = dict(positive=int(bits[:, j].sum()), forecast=float(forecast.sum()),
                             forecasts=checks, compatible=max(checks) <= float(TWO),
                             outside=tests['fast']['margin'][j] <= float(LIMIT),
                             inside=spans[j])
    result = answers['joint']
    x0 = learned['spindle'][0]
    decision = (result['compatible'] and not result['outside']
                and all(tests[k]['margin'][0] > LIMIT for k in ('split', 'after'))
                and all(0 < a <= b < 2*np.pi for a, b in spans[0])
                and any(a <= x0 <= b for a, b in spans[0]))
    return dict(n=len(data), commuting=int(model.free.sum()), tests=tests, depth=counts,
                answers=answers, resolves=bool(decision))
