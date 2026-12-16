"""Identify the attachment from one stock and predict a second stock's return."""

from functools import cache
from math import log, sqrt

import numpy as np

from . import native

# Inspected predictions on entry 1235. First read the lower at nine.
# The separate colour launch runs for eighteen writes with the same attachment.
FORECAST = {2: (.102515915, .190860162), 3: (.159069331, .008507842)}
N = 2**17
RADIUS = sqrt(log(2/.0002)/(2*N))+1e-8


@cache
def orders(parent):
    """Cyclic shifts, reversal and swaps of disjoint consecutive edges."""
    start = tuple((i, i+1) for i in range(1, 6))+((parent, 0),)
    todo, seen = [start], {start}
    while todo:
        w = todo.pop()
        moves = [w[::-1], w[1:]+w[:1]]
        for j, (a, b) in enumerate(zip(w, w[1:])):
            if set(a).isdisjoint(b):
                moves.append(w[:j]+(b, a)+w[j+2:])
        for item in moves:
            if item not in seen:
                seen.add(item)
                todo.append(item)
    return frozenset(seen)


def classify(rate):
    matches = [k for k, (lower, _) in FORECAST.items() if abs(rate-lower) <= RADIUS]
    if len(matches) != 1:
        raise ValueError("Unresolved attachment")
    return matches[0]


def comparison(sheet, parent, account):
    x = sheet[1][parent, 0][0]
    if x != account["visitor"]:
        raise ValueError("Check stationary exterior")
    lower, calendar = native.registered(sheet, parent, 5)
    colour, _ = native.registered(sheet, parent, 1)
    # Reflect the six positions when X attaches on the far half.
    word = tuple((a, b) if parent <= 3 else ((7-b, 7-a) if b else (7-a, 0))
                 for layer in calendar for a, b in layer)
    if word not in orders(min(parent, 7-parent)):
        raise ValueError("Unrelated service order")

    def hits(visitor, stop):
        v = visitor.injection @ np.ones((20, 1))/np.sqrt(20)
        y = visitor.evolve(stop, v)
        p = float(np.sum(abs(y[visitor.labels[:, -1]])**2))
        rng = np.random.default_rng([2026120202, x, visitor.stock, stop])
        return int(rng.binomial(N, p))

    first = hits(lower, 9)
    inferred = classify(first/N)
    predicted = FORECAST[inferred][1]
    observed = hits(colour, 18)
    return dict(holders=sheet[0], home=x, path=account["path"], exterior=account["price_numerator"],
                calendar=calendar, inferred=inferred, lower_hits=first,
                predicted=predicted, colour_hits=observed)


def report(balance):
    records = {name: {j: comparison(sheet, j, balance["entries"][name][str(j)])
                      for j in range(2, 6)}
               for name, sheet in native.guide.registration().items()}
    return dict(copies=N, radius=RADIUS, records=records)
