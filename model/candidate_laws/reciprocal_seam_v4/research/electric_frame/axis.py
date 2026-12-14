"""Identify the charge chart by terminal records and probe its coherent stabilizer."""

from functools import lru_cache
from itertools import combinations
from math import log, sqrt

import numpy as np

from ... import cell, charts
from ..charged_words.words import N, group


@lru_cache(maxsize=1)
def fixed():
    w = group()
    q = np.diag(cell.Q)
    ids = tuple(j for j, u in enumerate(w.charts) if np.linalg.norm(q @ u-u @ q) < 1e-11)
    if len(ids) != 4 or w.central not in ids:
        raise ValueError("The fixed electric chart changed")
    # Positive imaginary return on the lower names a sense of the half turn.
    h, = [j for j in ids if w.charts[j][4, 4].imag > .5]
    if w.table[h, h] != w.central:
        raise ValueError("Missing full turn")
    return w.unit, h, w.central, int(w.table[h, w.central])


def classes():
    w = group()
    seen, groups = set(), []
    for j in range(N):
        if j in seen:
            continue
        row = tuple(int(w.table[j, k]) for k in fixed())
        groups.append(row)
        seen.update(row)
    if len(seen) != N or len(groups) != N//4:
        raise ValueError("Inconsistent charge classes")
    return groups


def analyser():
    """Lower returns after the launch word followed by one of the twelve turns."""
    w = group()
    return np.array([[abs((w.charts[k] @ x)[4, 4])**2 for k in w.vertices]
                     for x in w.charts])


def identify(bank, observed, error):
    distances = np.max(abs(bank-observed), axis=1)
    ids = np.flatnonzero(distances <= error)
    if len(ids) != 1:
        raise ValueError("A reading does not identify a unique charge chart")
    return int(ids[0])


def read(trials=100_000, seed=673, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    groups = classes()
    values = analyser()
    bank = values[[x[0] for x in groups]]
    pairs = [values[list(row)] for row in groups]
    if max(float(np.max(abs(x-x[0]))) for x in pairs) > 1e-11:
        raise ValueError("A charge detector split a common orbit")
    distances = abs(bank[:, None]-bank)[np.triu_indices(len(groups), 1)]
    margins = [float(np.min(np.max(distances[:, pair], axis=1)))
               for pair in combinations(range(12), 2)]
    rng = np.random.default_rng(seed)
    hits = rng.binomial(trials, np.clip(values, 0, 1))
    error = sqrt(log(2*hits.size/risk)/(2*trials))+1e-10
    labels = [identify(bank[:, :2], k[:2]/trials, error) for k in hits]
    residual = float(np.max(abs(hits[:, 2:]/trials-bank[labels, 2:])))
    if residual > error:
        raise ValueError("The held settings rejected the decoded chart")
    return dict(trials=trials, seed=seed, risk=risk, error=error, residual=residual,
                labels=labels, hits=hits.tolist(), orbits=groups, margin=margins[0],
                single_max=max(len(set(np.round(x, 10))) for x in bank.T),
                resolving=sum(x > 2*error for x in margins))


def pulses(j):
    """Compile the chronological comparisons, keeping the charge at each pulse."""
    for p in group().words[j]:
        yield charts.pulse(p, 2*np.pi/5)
        yield charts.pulse(charts._opposites()[p], -2*np.pi/5)


def return_test(j, label):
    """Contrast an idle arm and a word, with or without a copy at each pulse."""
    q = np.asarray(cell.Q, dtype=int)
    start = label-1
    x = np.eye(5, dtype=complex)[:, start]
    copied = x.copy()
    fields = [0.]
    for u in pulses(j):
        x = u @ x
        # The idle route has zero current at every step.
        copied = (u @ copied)*(q == q[start])
        fields.append(float((abs(x)**2) @ (q-q[start])**2)/108)
    if np.linalg.norm(x-group().charts[j][:, start]) > 1e-11:
        raise ValueError("A native pulse changed")

    def fringe(a):
        return [float((1+a.real)/2), float((1+a.imag)/2)]

    return dict(label=label, word=j, terminal=fringe(x[start]), marked=fringe(copied[start]),
                field=fields, restore=float(abs(x[start])**2))
