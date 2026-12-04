"""Exact likelihood of primary service receipts with unobserved loads and guard outcomes."""

from itertools import count, product

import numpy as np


def _sum_loads(factors):
    """Sum a network of small integer tables, eliminating its narrowest variable first."""
    variables = {v for axes, _ in factors for v in axes}
    while variables:
        neighbors = {v: {v} for v in variables}
        for axes, _ in factors:
            for v in axes:
                neighbors[v].update(axes)
        v = min(variables, key=lambda x: (len(neighbors[x]), x))
        axes = sorted(neighbors[v])
        joint = 1
        other = []
        for scope, table in factors:
            if v not in scope:
                other.append((scope, table))
                continue
            # Axes within each stored table are sorted by identifier.
            shape = tuple(3 if x in scope else 1 for x in axes)
            joint = joint * table.reshape(shape)
        marginal = np.sum(joint, axis=axes.index(v))
        other.append((tuple(x for x in axes if x != v), marginal))
        factors = other
        variables.remove(v)
    value = 1
    for _, scalar in factors:
        value *= int(scalar)
    return value


def _weight(schedule, guards, oriented, prior):
    """Build only the backward load dependencies of the readings being compared."""
    variables = count()
    live = {}
    factors = []
    strict = np.array([[a+b == 2 and a != b for b in range(3)] for a in range(3)])
    for i in reversed(range(len(schedule))):
        a,b = schedule[i]
        after = [live.get(a), live.get(b)]
        if i not in guards and all(v is None for v in after):
            continue
        if guards.get(i) is False:
            # Quiet service leaves both loads intact. Reuse an existing load
            # index so quiet runs need no extra identity tensors.
            before = [v if v is not None else next(variables) for v in after]
            table = (~strict).astype(object)
            axes = before
        else:
            before = [next(variables), next(variables)]
            axes = before + [v for v in after if v is not None]
            table = np.zeros((3,)*len(axes), dtype=object)
            for x,y in product(range(3), repeat=2):
                fires = bool(strict[x,y])
                if i in guards and not fires:
                    continue
                if i in oriented and int(x == 2) != oriented[i]:
                    continue
                outputs = (1,1) if fires else (x,y)
                index = (x,y) + tuple(q for q,v in zip(outputs, after) if v is not None)
                table[index] = 1
        live[a], live[b] = before
        order = sorted(range(len(axes)), key=axes.__getitem__)
        factors.append((tuple(sorted(axes)), table.transpose(order)))
    for v in live.values():
        factors.append(((v,), np.array(prior, dtype=object)))
    owners = {v for pair in schedule for v in pair}
    return _sum_loads(factors) * sum(prior)**(len(owners)-len(live))


def measure(schedule, births, observations=None, *, prior=(1,5,1)):
    """Count complete preparations for each binary word of oriented strict births.

    An edge is oriented as listed. Bit one means its left owner saw the double.
    An omitted guard is marginalized; in particular a quiet reading must not be
    silently substituted for an unread service. The denominator retains every
    preparation, including those on which the selected births did not occur.
    """
    schedule = tuple(tuple(edge) for edge in schedule)
    births = tuple(births)
    observations = dict(observations or {})
    if any(len(edge) != 2 or edge[0] == edge[1] for edge in schedule):
        raise ValueError("A service requires two distinct owners")
    if len(set(births)) != len(births) or any(type(i) is not int or not 0 <= i < len(schedule)
                                              for i in (*births, *observations)):
        raise ValueError("Unregistered or repeated observation")
    if any(type(x) is not bool for x in observations.values()):
        raise ValueError("Observed service outcomes must be strict or quiet")
    if len(prior) != 3 or any(type(x) is not int or x < 0 for x in prior) or sum(prior) == 0:
        raise ValueError("Expected three nonnegative integer preparation weights")
    owners = {v for pair in schedule for v in pair}
    guards = {**observations, **dict.fromkeys(births, True)}
    if any(observations.get(i) is False for i in births):
        weights = [0] * (2**len(births))
    else:
        weights = [_weight(schedule, guards, dict(zip(births, bits)), prior)
                   for bits in product((0,1), repeat=len(births))]
    return {"weights": weights, "denominator": sum(prior)**len(owners)}
