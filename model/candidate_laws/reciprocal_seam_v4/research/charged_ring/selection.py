"""Compare six-donor assignments by the sum of twelve electric readings."""

from itertools import combinations

import numpy as np
import sympy as sy

from .wiring import OPENINGS, RIM, SINKS, Source, cables, fields, wiring

CHOICES = tuple(combinations(range(12), 6))
IDS = {frozenset(c): j for j, c in enumerate(CHOICES)}


def prices(layout):
    """Integer evaluation of the grounded electric energy. Include every parked cable."""
    d, _ = wiring(cables(layout))
    inverse = (d[1:, :]*d[1:, :].T).inv()
    scale = sy.ilcm(*(x.q for x in inverse))
    kernel = sy.diag(0, inverse*scale)
    # At most nine positive and nine negative units. Bound every partial sum.
    if 18**2*max(map(abs, kernel)) >= 2**63:
        raise ArithmeticError("Use a wider integer accumulator")
    base = np.zeros((len(CHOICES), d.rows), dtype=np.int64)
    base[:, 18] = 3
    base[:, SINKS] = 1
    base[np.arange(len(CHOICES))[:, None], np.array(CHOICES)+(0 if layout == "rim" else 27)] = -1
    gram = np.asarray(kernel, dtype=np.int64)
    potential = base @ gram
    costs = (base*potential).sum(axis=1)[:, None] - 6*potential[:, :12] + 9*gram.diagonal()[:12]
    return costs, int(scale)


def bookings(j, sizes):
    occupied = frozenset(CHOICES[j])
    for size in sizes:
        for i in range(12):
            pairs = [((i+k) % 12, (i+k+1) % 12) for k in range(0, 2*size, 2)]
            if all((x in occupied) != (y in occupied) for x, y in pairs):
                target = IDS[occupied.symmetric_difference(v for pair in pairs for v in pair)]
                yield target, pairs


def neighbours(j, sizes=(1, 3)):
    for target, _ in bookings(j, sizes):
        yield target


def descend(scores, sizes):
    """All strictly descending choices. No preference on ties."""
    depth = np.zeros(len(scores), dtype=int)
    ends = []
    for j in np.argsort(scores):
        lower = [i for i in neighbours(j, sizes) if scores[i] < scores[j]]
        if lower:
            depth[j] = 1 + max(depth[i] for i in lower)
        else:
            ends.append(int(j))
    return ends, int(depth.max())


def selection(layout):
    costs, scale = prices(layout)
    scores = costs.sum(axis=1)
    best = [CHOICES[i] for i in np.flatnonzero(scores == scores.min())]
    single, _ = descend(scores, (1,))
    double, _ = descend(scores, (1, 2))
    ends, steps = descend(scores, (1, 3))
    return dict(minima=best, sum_of_squares=str(sy.Rational(int(scores.min()), scale)),
                single_stops=len(single), double_stops=len(double),
                stops=len(ends), max_improvements=steps)


def controller(opening):
    """Start with six consecutive departures. Replay every accepted change and survey."""
    if opening not in OPENINGS:
        raise ValueError("Use the first strict comparison to break ties")
    costs, scale = prices("paired")
    scores = costs.sum(axis=1)
    j = IDS[frozenset(range(6))]
    s = Source(opening=opening, selected=CHOICES[j])
    log = []
    while True:
        s.put(0)
        total = 0
        for edge in RIM:
            total += s.field.dot(s.field)
            s.swap(*edge)
        if total*scale != int(scores[j]):
            raise ValueError("Measured stopping prices disagree with the grounded calculation")
        log.append(dict(donors=CHOICES[j], squares=str(total)))
        options = {i: pairs for i, pairs in bookings(j, (1, 3)) if scores[i] < scores[j]}
        if not options:
            break
        tie = 1-2*opening.collar[0]
        nxt = min(options, key=lambda i: (scores[i], tie*i))
        for a, b in options[nxt]:
            s.deliver(27+a, 27+b)
        j = nxt
    parity = CHOICES[j][0]
    if s.field != fields(parity)[0]:
        raise ValueError("The chosen source is outside the alternating release")
    return dict(parity=parity, log=log, comparisons=len(s.journal),
                peak=str(max(row[-1] for row in s.journal)))
