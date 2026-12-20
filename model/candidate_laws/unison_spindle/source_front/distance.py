"""Look for distinct time profiles among detectors at one exact distance."""

import numpy as np
from scipy.linalg import helmert
from scipy.special import ndtri, rel_entr

from . import forecast, shape

DISTANCES = (1, 2, 3)
ORDERS = (2, 3, 4)
TESTS = len(DISTANCES)*len(ORDERS)*len(shape.DESIGNS)*len(forecast.CHANNELS)
RISK = .01/(2*TESTS)


def signs(prediction, observed):
    """Orthonormal contrasts remove an arbitrary constant at every detector."""
    n = len(prediction)
    if n < 3 or not prediction.size:
        return {k: None for k in ORDERS}
    centre = helmert(n)
    x = centre@prediction.reshape(n, -1)
    y = centre@observed.reshape(n, -1)
    left, strength, right = np.linalg.svd(x, full_matrices=False)
    score = left.T@y@right.T
    results = {}
    for k in ORDERS:
        if len(strength) < k or strength[k-1] <= 1.e-8:
            results[k] = None
            continue
        block = score[:k, :k]
        value = np.linalg.det(block)
        if not np.isclose(shape.expand(block), value, rtol=1.e-9, atol=1.e-10):
            raise ArithmeticError('unstable minor')
        results[k] = int(np.sign(value))
    return results


def tests(channel, trial, full, observed):
    results = {}
    for design, model in zip(shape.DESIGNS, [trial.reports, full], strict=True):
        difference = model[channel][1, :len(observed)]-model[channel][0, :len(observed)]
        for d in DISTANCES:
            keep = trial.distance[channel] == d
            choices = signs(difference[:, keep], observed[:, keep])
            for k, sign in choices.items():
                results[f'{channel}_{design}_d{d}_k{k}'] = dict(
                    success=sign == 1, missing=sign is None, tie=sign == 0)
    return results


def separation(wins, n):
    """Lower bound on the average Frobenius distance from lower rank."""
    f = wins/n
    if f <= .5:
        return 0.
    left, right = .5, f
    for _ in range(50):
        p = (left+right)/2
        divergence = rel_entr(f, p)+rel_entr(1-f, 1-p)
        if n*divergence >= -np.log(RISK):
            left = p
        else:
            right = p
    return float(np.sqrt(6)*ndtri(left))


def summarize(rows):
    if not rows or len(rows[0]) != TESTS or any(row.keys() != rows[0].keys() for row in rows):
        raise ValueError('incomplete distance checks')
    result = {}
    for name in rows[0]:
        items = [row[name] for row in rows]
        wins = sum(r['success'] for r in items)
        result[name] = dict(wins=wins, missing=sum(r['missing'] for r in items),
                            ties=sum(r['tie'] for r in items),
                            lower=shape.lower_count(len(rows), wins, RISK),
                            separation=separation(wins, len(rows)))
    return result
