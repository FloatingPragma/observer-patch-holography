"""One unchanged lower crosses between two ordinary contacts on a five-holder tree."""

from itertools import product

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector, WORK_PER_PHASE
from ..charged_tip import meter
from . import frequency, transfer_plan as plan, visit

EDGES = ((1, 0), (1, 2), (2, 3), (3, 4))
ROUTE = (1, 2, 3, 0, 1, 2, 3)


def cross(f, h, *, dephase=False):
    """Swap the two input columns into the new seats. No extra release on the route."""
    s = Sector(EDGES, {i: 5 if i == 1 else 0 for i in range(5)}, (f, -1, -2, h))
    seat = [next(j for j, w in enumerate(s.words) if w[i]) for i in range(5)]
    x, prep = visit.prepare(f)
    columns = np.eye(5)[:, [seat[1], seat[0]]]
    start = columns @ x
    trace = []
    for edge in ROUTE:
        columns = columns[s.swaps[edge]]
        trace.append([list(s.fluxes[j]) for j in columns.argmax(axis=0)])
    if not np.array_equal(columns, np.eye(5)[:, [seat[3], seat[4]]]):
        raise ValueError("Wrong charge or orientation at delivery")
    y = columns @ x
    before, after = s.work(start, (0,)), s.work(y, (3,))
    if dephase:
        rho = np.diag(abs(y)**2)
    else:
        rho = np.outer(y, y.conj())
    records = []
    for t in plan.WAITS:
        # Only the destination contact is live. Keep every idle field in the price.
        u = expm(-1j*t*s._generator((3,)))
        p = np.diag(u @ rho @ u.conj().T).real[seat]
        if np.max(abs(p[:3])) > 1e-12 or abs(sum(p)-1) > 1e-12:
            raise ValueError("Missing or leaked charge")
        records.append(dict(wait=t, home=float(p[3]), tip=float(p[4])))
    back = y
    for edge in reversed(ROUTE):
        back = back[s.swaps[edge]]
    if not np.array_equal(back, start):
        raise ValueError("Return failed")
    return dict(yield_rate=prep["kept"], flux=trace, before=before, after=after,
                switch=(after["total"]-before["total"])/WORK_PER_PHASE, rows=records)


def sample(clock):
    """Count all four destinations and waits, including the two same-bias controls."""
    rng = np.random.default_rng(plan.SEED)
    settings = list(product(frequency.FIELDS, repeat=2))
    tail = .01/(2*len(settings)*len(plan.WAITS))
    prices = {r["field"]: r["addition"] for r in clock["rows"]}
    rows = []
    for f, h in settings:
        target = plan.forecast(clock, f, h)
        observed = cross(f, h)
        decohered = cross(f, h, dephase=True)
        for t, a, b, c in zip(plan.WAITS, target["rows"], observed["rows"],
                              decohered["rows"], strict=True):
            if t != a["wait"] or t != b["wait"] or t != c["wait"]:
                raise ValueError("Mismatched receiver counts")
            k = int(rng.binomial(plan.TRIALS, b["tip"]))
            b.update(count=k, interval=meter.interval(k, plan.TRIALS, tail),
                     dephased=c["tip"])
        # The zero-wait bank reads the transported occupation before any release.
        switches = [2*(h-f)*scale*p/3 for scale, p in product(
            clock["colour"]["field"], observed["rows"][0]["interval"])]
        observed["switch_interval"] = [min(switches), max(switches)]
        observed["excess"] = [prices[f][i]+v-prices[h][1-i]
                              for i, v in enumerate(observed["switch_interval"])]
        rows.append(dict(prediction=target, observed=observed))
    return dict(seed=plan.SEED, trials=plan.TRIALS, rows=rows)
