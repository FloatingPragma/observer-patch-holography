"""Accord's controlled L0 preparation, actual repair, and delivery.

One doublet and four targets per home survive between offers. The fresh
two-hand probe returns a sharp sign even on refused contacts.
"""

from functools import lru_cache
from math import pi
from random import Random
import numpy as np
from .memory import directions, instrument
from .encounter import star

BRIDGE = 0.5
LENGTH = 2 * pi


@lru_cache(None)
def gates():
    return instrument(4, BRIDGE, directions(), LENGTH)


@lru_cache(None)
def sector(j, high):
    basis, S, _ = star(4, j, not high)
    P = basis @ basis.T
    assert abs(round(4 - S) - (4 - S)) < 1e-10
    return P, round(4 - S), P / len(basis.T)


def ask(rng, rho):
    port = rng.randrange(12)
    k = gates()[port]
    alternatives = k @ rho @ k.conj().transpose(0, 2, 1)
    p = np.trace(alternatives, axis1=1, axis2=2).real
    assert abs(p.sum() - 1) < 1e-10 and p.min() >= -1e-12
    mark = int(rng.random() < p[1])
    return port, mark, alternatives[mark] / p[mark]


def publish(pages, edges):
    """Simultaneous neighbourhood union at each delivery version."""
    known = [{i} for i in range(len(pages))]
    seen = [{i: 0} for i in range(len(pages))]
    for v in range(1, len(pages) + 1):
        more = [row.copy() for row in known]
        for a, b in edges:
            i, j = a // 12, b // 12
            more[i].update(known[j])
            more[j].update(known[i])
        for i, row in enumerate(more):
            for home in row - known[i]:
                seen[i][home] = v
        known = more
        if all(len(row) == len(pages) for row in known):
            return [
                [dict(arrival=times[h], **pages[h]) for h in sorted(times)]
                for times in seen
            ]
    raise ValueError("disconnected enrollment")


def run(board, *, level, seed, observer):
    if level != 0 or board.cells != 20:
        raise ValueError(
            "Accord currently supports only the controlled L0 preparation."
        )
    rng = Random(seed)
    labels = [(j, h) for j in (1, 2) for h in (False, True)] * 5
    loads = [0, 2] * 10
    rng.shuffle(labels)
    rng.shuffle(loads)
    sites = range(20)
    states = [sector(*label)[2] for label in labels]
    journals = [
        dict(
            home=i,
            load=loads[i],
            j=labels[i][0],
            cost=sector(*labels[i])[1],
            records=[],
        )
        for i in sites
    ]
    ticks = [0] * 20
    edges = list(board.external)
    for _ in range(10000):
        rng.shuffle(edges)
        for a, b in edges:
            i, j = a // 12, b // 12
            u, x, states[i] = ask(rng, states[i])
            v, y, states[j] = ask(rng, states[j])
            ticks[i] += x
            ticks[j] += y
            before = [loads[i], loads[j]]
            if x * y:
                half, odd = divmod(sum(before), 2)
                extra = rng.randrange(2) if odd else 0
                loads[i], loads[j] = half + extra, half + odd - extra
                if loads[i] != before[0]:
                    states[i], states[j] = states[j], states[i]
            event = dict(
                seam=[a, b],
                before=before,
                after=[loads[i], loads[j]],
                axis=[u, v],
                mark=[x, y],
                tick=[ticks[i], ticks[j]],
                version=[len(journals[h]["records"]) + 1 for h in (i, j)],
            )
            for h in (i, j):
                journals[h]["records"].append(event)
        assert sum(loads) == 20
        if all(a == 1 for a in loads):
            break
    else:
        raise RuntimeError("No settlement within the sweep limit.")
    for i in sites:
        # A single terminal projective measurement of j and star price.
        sectors = [(j, h) for j in (1, 2) for h in (False, True)]
        p = [float(np.trace(sector(*lab)[0] @ states[i]).real) for lab in sectors]
        assert abs(sum(p) - 1) < 1e-9 and min(p) > -1e-10
        j, h = rng.choices(sectors, [max(0.0, x) for x in p])[0]
        journals[i]["final"] = dict(
            j=j, cost=sector(j, h)[1], load=loads[i], tick=ticks[i]
        )
    delivered = publish(journals, edges)
    return dict(
        records=journals[observer]["records"],
        delivered=delivered[observer],
        receivers=len(delivered),
        scope="Controlled L0. Load consensus and terminal recorded comparisons.",
    )
