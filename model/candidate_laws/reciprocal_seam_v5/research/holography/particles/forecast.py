"""Local charge-only forecasts valid also for unknown spectator mixtures."""

from collections import Counter
import json
from math import log
import sys

import numpy as np

from . import detectors as data
from . import exchange as ex

RISK = .001
COMPARISONS = 600000
NUMERIC = 1e-10
POOLED = ex.STOPS[:4]+ex.TEST[:2]
PULSES = np.r_[data.N[:4], data.N_TEST, data.N_TEST]


def radius(squares, comparisons=COMPARISONS):
    return np.sqrt(.5*log(2*comparisons/RISK)*squares)


def decode(rows, frequencies, sizes, targets, n=1, fresh=False, comparisons=COMPARISONS,
           terminal=data.N_TEST):
    """Estimate linear functionals. Use fixed weights for unequal shot counts."""
    scale = np.sqrt(sizes)
    a = rows[:, 1:]
    inverse = np.linalg.pinv(scale[:, None]*a)*scale
    weights = targets[:, 1:] @ inverse
    bias = targets[:, 0]-weights @ rows[:, 0]
    residual = np.sum(abs(targets[:, 1:]-weights @ a), axis=1)
    if max(residual) > 1e-9:
        raise ArithmeticError("Unresolved target")
    sampling = radius(((weights**2) @ (1/sizes)+int(fresh)/terminal)/n, comparisons)
    slack = residual+6*NUMERIC*(1+np.sum(abs(weights), axis=1))
    return frequencies @ weights.T+bias, sampling+slack


def predict(q, stops, frequencies, sizes, targets, n=1, fresh=False):
    return decode(ex.reader(q, stops), frequencies, sizes, targets, n, fresh)


def group_ids(q, early):
    """Stratify by a disjoint pair of stops. No class enters the group inversion."""
    anchors = ex.STRATA @ ex.reader(q, (24, 30)).T
    return np.linalg.norm(early[:, None, -2:]-anchors, axis=2).argmin(axis=1)


def individual(q, early, banks):
    """One reader per opening. The controls compare against the same prediction."""
    target = ex.reader(q, ex.TEST)
    estimate, error = predict(q, ex.STOPS, early, data.N, target, fresh=True)
    counts, largest = [], []
    for trial in banks:
        miss = abs(trial-estimate)
        counts.append(int(np.count_nonzero(miss > error)))
        largest.append(float(np.max(miss/error)))
    scalar = target @ ex.SCALAR
    scalar_error = radius(1/data.N_TEST)+6*NUMERIC
    differ = np.any(abs(banks[0]-scalar) > scalar_error, axis=1)
    return dict(n=len(early), failures=counts, max_ratio=largest,
                radii=error.tolist(), scalar_failures=int(sum(differ)))


def pooled(q, early, banks):
    # No held stop or estimated parameter enters the partition.
    strata = group_ids(q, early)
    groups = []
    for s in np.unique(strata):
        take = strata == s
        n = int(sum(take))
        rates = np.r_[early[take, :4].mean(axis=0), banks[0][take, :2].mean(axis=0)]
        weights, width = predict(q, POOLED, rates, PULSES,
                                 np.stack((ex.SIGN, ex.SYMMETRIC)), n)
        pred, err = predict(q, POOLED, rates, PULSES, ex.reader(q, (29,)), n, fresh=True)
        measured = [float(b[take, 2].mean()) for b in banks]
        groups.append(dict(stratum=int(s), n=n, sign=float(weights[0]), sign_error=float(width[0]),
                           symmetric=float(weights[1]), symmetric_error=float(width[1]),
                           prediction=float(pred[0]), allowance=float(err[0]), observed=measured,
                           failed=[bool(abs(r-pred[0]) > err[0]) for r in measured]))
    return groups


def assess(records):
    answer = {}
    totals = Counter()
    groups = []
    for c, b in np.unique(records.charges, axis=0):
        q = int(abs(b-c))
        take = np.all(records.charges == [c, b], axis=1)
        early = records.early[take]
        banks = [x[take] for x in (records.held, records.common, records.local)]
        name = f"{c}/{b}"
        results = individual(q, early, banks)
        for key, v in zip(("held", "common", "local"), results["failures"], strict=True):
            totals[key] += v
        totals["scalar"] += results["scalar_failures"]
        answer[name] = results
        groups.extend(dict(charges=name, **g) for g in pooled(q, early, banks))
    if len(records.early)*12+len(groups)*5 > COMPARISONS:
        raise ValueError("Exceeds the confidence budget")
    return dict(individual=answer, failures=dict(totals), groups=groups)


if __name__ == "__main__":
    print(json.dumps(assess(data.read(sys.argv[1])), indent=2))
