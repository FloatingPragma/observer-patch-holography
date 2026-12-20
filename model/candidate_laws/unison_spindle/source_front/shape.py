"""One spatial projection per distance, with independent detector errors."""

from math import comb

import numpy as np

from . import forecast

# Use each listed exact distance, with the last also taking all greater distances.
BANDS = ((1, 2), (1, 3), (1, 2, 3), (1, 2, 3, 4))
MASKS = ('first', 'two', 'three', 'four', 'early')
DESIGNS = ('opening', 'transfers')
TESTS = len(forecast.CHANNELS)*(len(MASKS)+len(DESIGNS)*len(BANDS))
RISK = .01/TESTS


def margins(means, answers, distance):
    """Orient the forecasts before learning which sign the original booking has."""
    left, right = means
    def score(length, selected, early=False):
        a, b = left[:length, selected], right[:length, selected]
        if early:
            a, b = left[-1:, selected], right[-1:, selected]
        return float(((b-a)*(answers[:length, selected]-(a+b)/2)).sum())
    return dict(first=score(1, distance == 1), two=score(len(answers), distance >= 2),
                three=score(len(answers), distance >= 3), four=score(len(answers), distance >= 4),
                early=score(1, distance >= 2, early=True))


def masks(distance, bands):
    return [distance == d for d in bands[:-1]]+[distance >= bands[-1]]


def design(matrix, distance, bands):
    """Pick each spatial vector before inspecting any answer in either experiment."""
    n = len(matrix)
    if n <= len(bands):
        return None
    directions, basis = [], []
    remove = np.eye(n)-1/n
    for keep in masks(distance, bands):
        block = matrix[:, keep].reshape(n, -1)
        if not block.size:
            return None
        left, singular, right = np.linalg.svd(remove@block, full_matrices=False)
        if singular[0] <= 1.e-8:
            return None
        vector = left[:, 0]
        directions.append(right[0])
        basis.append(vector)
        remove -= np.outer(vector, vector)
    time = np.array(basis)
    np.testing.assert_allclose(time@time.T, np.eye(len(time)), rtol=0., atol=1.e-8)
    np.testing.assert_allclose(time.sum(axis=1), 0., rtol=0., atol=1.e-8)
    return directions, time


def project(matrix, distance, bands, frame):
    weights, time = frame
    signals = [matrix[:, keep].reshape(len(matrix), -1)@w for keep, w in
               zip(masks(distance, bands), weights, strict=True)]
    return time@np.stack(signals, axis=1)


def determinant(predicted, observed, distance, bands):
    frame = design(predicted, distance, bands)
    if frame is None:
        return None
    model = project(predicted, distance, bands, frame)
    sample = project(observed, distance, bands, frame)
    strength = float(np.linalg.svd(model, compute_uv=False)[-1])
    if strength <= 1.e-8:
        return None
    # Also evaluate both determinants directly by row expansion.
    signal, answer = np.linalg.det(model), np.linalg.det(sample)
    for value, matrix in [(signal, model), (answer, sample)]:
        check = expand(matrix)
        if not np.isclose(value, check, rtol=1.e-9, atol=1.e-10):
            raise ArithmeticError('determinant mismatch')
    return dict(predicted_minimum=strength, sign=int(np.sign(signal)*np.sign(answer)))


def expand(matrix):
    if len(matrix) == 1:
        return matrix[0, 0]
    return sum((-1)**j*entry*expand(np.delete(matrix[1:], j, axis=1))
               for j, entry in enumerate(matrix[0]))


def tests(channel, trial, full, answer, observed, positive):
    distance = trial.distance[channel]
    means = trial.reports[channel]
    votes = margins(means, answer, distance)
    results = {f'{channel}_{k}': dict(success=bool((v > 0) == positive), tie=(v == 0))
               for k, v in votes.items()}
    for label, inputs in zip(DESIGNS, [means, full[channel]], strict=True):
        diff = inputs[1, :len(observed)]-inputs[0, :len(observed)]
        for bands in BANDS:
            name = ''.join(map(str, bands))
            row = determinant(diff, observed, distance, bands)
            results[f'{channel}_{label}_{name}'] = dict(
                success=row is not None and row['sign'] == 1, missing=row is None,
                tie=row is not None and row['sign'] == 0,
                forecast_minimum=None if row is None else row['predicted_minimum'])
    return results


def tail(n, wins):
    return sum(comb(n, i) for i in range(wins, n+1))/2**n


def lower_count(n, wins, risk=RISK):
    """If at most k are unrestricted, even k sure wins leave n-k fair trials."""
    for k in range(wins+1):
        if tail(n-k, wins-k) > risk:
            return k
    raise ArithmeticError('impossible winning count')


def summarize(rows):
    if not rows or len(rows[0]) != TESTS or any(row.keys() != rows[0].keys() for row in rows):
        raise ValueError('incomplete test family')
    results = {}
    for key in rows[0]:
        items = [row[key] for row in rows]
        wins = sum(r['success'] for r in items)
        strength = [r['forecast_minimum'] for r in items if r.get('forecast_minimum') is not None]
        results[key] = dict(wins=wins, ties=sum(r['tie'] for r in items),
                            missing=sum(r.get('missing', False) for r in items),
                            tail=tail(len(items), wins),
                            lower=lower_count(len(items), wins))
        if strength:
            results[key]['median_minimum'] = float(np.median(strength))
    return results
