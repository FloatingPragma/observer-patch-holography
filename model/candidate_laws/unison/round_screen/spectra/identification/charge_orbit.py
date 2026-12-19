"""An alternative comparator on Arc's delivered L0-1801 opening."""
from collections import Counter
from itertools import combinations

import numpy as np

from .... import charge_modes as cm
from .....chime import sphere


def states():
    for a in range(20):
        for b, c in combinations((i for i in range(20) if i != a), 2):
            yield a, b, c


def orbit(layers, initial):
    """Trace the full-swap limit up to the loss of the double."""
    # Send a name along every wire, even when equal loads meet.
    source = np.arange(20)
    count = np.zeros(20, int)
    meet = Counter()
    for layer in layers:
        x, y = layer.T
        a, b = source[x], source[y]
        meet.update(zip(a, b, strict=True))
        meet.update(zip(b, a, strict=True))
        count[a] += 1
        count[b] += 1
        source[x], source[y] = b, a
    step = np.argsort(source)

    def trace(triple):
        path, swaps = [], []
        a, b, c = triple
        while not (meet[a, b] or meet[a, c]):
            path.append([int(a), int(b), int(c)])
            # A contact between vacancies makes no random choice.
            swaps.append(int(count[a]+count[b]+count[c]-2*meet[b, c]))
            a, b, c = step[a], min(step[b], step[c]), max(step[b], step[c])
            if (a, b, c) == triple:
                return path, swaps
        return [], len(path)+1

    cycles, chains = Counter(), []
    for triple in states():
        path, k = trace(triple)
        if path:
            cycles[len(path)] += 1
        else:
            chains.append(k)
    cycle_count = {str(d): m//d for d, m in sorted(cycles.items())}
    path, swaps = trace(initial)
    if not path:
        raise ValueError("the double meets a vacancy")
    return dict(layers=len(layers), cycles=cycle_count, transient=len(chains),
                longest=max(chains), path=path, swaps=swaps)


def native(layers, initial, period, repeats):
    """Exact fair-sign weights. A missing double permanently fails the endpoint test."""
    lookup = {s:i for i, s in enumerate(states())}
    homes = np.array(list(lookup))
    gates = []
    for x, y in np.vstack(layers):
        swap = np.arange(20)
        swap[x], swap[y] = y, x
        moved = swap[homes]
        moved[:, 1:] = np.sort(moved[:, 1:], axis=1)
        partner = np.array([lookup[tuple(s)] for s in moved])
        # Moving both the double and a vacancy means a strict repair.
        loss = (moved[:, 0] != homes[:, 0]) & np.any(moved[:, 1:] != homes[:, 1:], axis=1)
        gates.append((partner, loss))
    mass = np.zeros(len(lookup), dtype=object)
    mass[lookup[initial]] = 1
    endpoint = homes[:, 0] == initial[0]
    result = []
    for i in range(1, period*repeats+1):
        for partner, loss in gates:
            mass += mass[partner]
            mass[loss] = 0
        if i % period == 0:
            mass[~endpoint] = 0
            result.append(int(mass.sum())/(1 << (i*len(gates))))
    return result


def compare(info):
    if (info["level"], len(info["faces"])) != (0, 20):
        raise ValueError("use L0-1801")
    loads = sphere._codes(info).reshape(20, -1, 3)[:, 2, 0]//27
    initial = tuple(map(int, np.r_[np.flatnonzero(loads == 2), np.flatnonzero(loads == 0)]))
    if initial != (10, 8, 18) or np.count_nonzero(loads == 2) != 1:
        raise ValueError("different third opening")
    layers = list(cm.stages(info))
    result = orbit(layers, initial)
    result["native_returns"] = native(layers, initial, len(result["path"]), 10)
    result["alternative_lower"] = (1-2**-16)**(10*sum(result["swaps"]))
    return result
