"""Finite public history of local comparisons. Visit order is never elapsed time."""

from collections import deque
from dataclasses import dataclass
from math import fsum

import numpy as np

from ..law import Repair
from .contact import QUIET, Report, compare, seed, table
from .words import energy


@dataclass(frozen=True)
class Visit:
    home: int
    parents: tuple[int, ...]
    result: Report
    gain: float


@dataclass(frozen=True)
class History:
    initial: tuple[Report, ...]
    visits: tuple[Visit, ...]
    final: tuple[Report, ...]
    last: tuple[int, ...]


def start(net, seeds):
    initial = [QUIET]*len(net.neighbours)
    for x, sign, component in seeds:
        if x not in range(len(initial)) or initial[x] != QUIET:
            raise ValueError("Use distinct seed homes on the sphere")
        initial[x] = seed(sign, component)
    return tuple(initial)


def settle(net, initial, repair=Repair(), reverse=False):
    """A changed home rebooks its neighbours. Negative references name initial words."""
    n = len(net.neighbours)
    if len(initial) != n:
        raise ValueError("Missing initial reports")
    order = np.argsort(net.ballot)
    pending = deque(map(int, order[::-1] if reverse else order))
    booked = set(pending)
    live = list(initial)
    last = [-1-x for x in range(n)]
    records = []
    while pending:
        x = pending.popleft()
        booked.remove(x)
        adjacent = tuple(map(int, net.neighbours[x]))
        parents = tuple(last[y] for y in (x, *adjacent))
        out, gain = compare(live[x], [live[y] for y in adjacent], net.weight[x], repair)
        last[x] = len(records)
        records.append(Visit(x, parents, out, gain))
        if out != live[x]:
            live[x] = out
            for y in (x, *adjacent):
                if y not in booked:
                    pending.append(y)
                    booked.add(y)
    return History(tuple(initial), tuple(records), tuple(live), tuple(last))


def cost(net, reports, repair):
    return energy(net, [r.counter for r in reports], [r.word for r in reports], repair)


def check(net, log, repair):
    """A reader compares all four signed addresses and every retained no-change booking."""
    n = len(net.neighbours)
    if len(log.initial) != n:
        raise ValueError("Incomplete initial record")
    top = [-1-x for x in range(n)]
    current = list(log.initial)
    stale = set(range(n))
    changes = []
    for i, row in enumerate(log.visits):
        x = row.home
        if x not in range(n):
            raise ValueError("Unknown home")
        star = (x, *map(int, net.neighbours[x]))
        if row.parents != tuple(top[y] for y in star):
            raise ValueError("Stale or mismatched comparison")
        out, gain = compare(current[x], [current[y] for y in star[1:]], net.weight[x], repair)
        if row.result != out or abs(row.gain-gain) > 1e-10 or not np.isfinite(row.gain):
            raise ValueError("Changed report or cost")
        top[x] = i
        stale.discard(x)
        if out != current[x]:
            current[x] = out
            changes.append(gain)
            stale.update(star)
    if stale or tuple(current) != log.final or tuple(top) != log.last:
        raise ValueError("Missing terminal comparison")
    total = fsum(changes)
    error = cost(net, log.initial, repair)-cost(net, current, repair)-total
    if abs(error) > 1e-8*n:
        raise ArithmeticError("Local gains fail the full energy comparison")
    return {"visits": len(log.visits), "writes": len(changes),
            "unchanged": len(log.visits)-len(changes), "released_mean": total,
            "smallest_gain": min(changes, default=None), "account_error": error}


def certificate(net, repair):
    rows = table(repair)
    choices = [r[0] for r in rows]
    first = choices[0]
    target = choices[-1]
    # The first polarization can increase the exchange cost of three edges.
    spin = float(net.weight.sum(axis=(1, 2, 3)).max())
    gain = -rows[0][1]-(10/3)*repair.coupling*spin
    if (repair.coupling < 0 or first < 1 or choices != sorted(choices)
            or min(r[2] for r in rows) <= 1e-9 or choices[3*first] != target
            or gain <= 1e-9):
        raise ValueError("The two-stage growth bound does not apply")
    return {"best_from_neighbour_sum": choices, "first_write_gain_lower": gain,
            "strict_margin": min(r[2] for r in rows), "magnitude": target,
            "writes_per_home_at_most": 1+target-first}
