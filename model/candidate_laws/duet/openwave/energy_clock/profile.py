"""Read a dipole profile from consecutive reports, without fitting a potential."""

from fractions import Fraction as Q
import json
from pathlib import Path
from random import Random
import sys

import numpy as np

from model.candidate_laws.duet.receipts import same
from .. import dipole
from . import bounds, echo, landmarks as lm, prepare, weigh

OUT = Path(__file__).with_suffix(".json")
R = Q(24, 25)


def distances(adj):
    dist = np.full((20, 20), 99)
    np.fill_diagonal(dist, 0)
    dist[np.arange(20)[:, None], adj] = 1
    for i in range(20):
        dist = np.minimum(dist, dist[:, i, None] + dist[i])
    assert np.all(dist.max(axis=0) == 5)
    assert np.all(dist[0] + dist[13] == 5)
    return dist


def forecasts(adj, dist):
    """Certify resistance at all separations and second moments of the reading."""
    cost = [Q(0), Q(19, 30), Q(9, 10), Q(16, 15), Q(17, 15), Q(7, 6)]
    _, inc, _ = prepare.graph()
    lap = inc @ inc.T
    # Double centering followed by a Laplacian check, in units of 1/60.
    assert all((60 * r).denominator == 1 for r in cost)
    units = np.array([int(60 * r) for r in cost])[dist]
    assert np.all(units.sum(axis=1) == units.sum(axis=1)[0])
    assert np.array_equal(-lap @ units, 120 * np.eye(20) - 6)
    coefficients = []
    for h in range(3):
        for end in bounds.ready(h):
            p = Q(end, bounds.F)
            coefficients.append((R**2 / p, (1 - R) ** 2 / (1 - p)))
    times = []
    for t in range(20):
        if t == lm.ORIGIN:
            continue
        ix = [i for i in range(20) if i not in (lm.ORIGIN, t)]
        m = lap[np.ix_(ix, ix)]
        guess = np.linalg.solve(m, np.full(len(ix), 3.0))
        half = np.rint(2 * guess).astype(int)
        assert np.all(m @ half == 6) and 0 < min(half) <= max(half) <= 50
        times.append(int(max(half)))
        # A return to the origin is terminal. Before departure its bound is 4.
        future = [Q(1)] * 20
        for i, n in zip(ix, half, strict=True):
            future[i] += Q(int(n), 20)
        for i in [lm.ORIGIN, *ix]:
            here = Q(4) if i == lm.ORIGIN else future[i]
            # Convex in each p, so even different endpoint choices are safe.
            upper = sum(
                max(a * future[j] + b * here for a, b in coefficients) for j in adj[i]
            )
            assert upper < 3 * here
    return cost, max(times) / 2


def one(stream, rates):
    """Stop each product at its own first visit, otherwise at the common return."""
    cursor = lm.ORIGIN
    weight = 1.0
    hits = np.zeros(20)
    while True:
        a, b, h, paid = next(stream)
        if a != cursor:
            continue
        p = rates[h]
        if not paid:
            weight *= (1 - float(R)) / (1 - p)
            continue
        weight *= float(R) / p
        cursor = b
        if cursor == lm.ORIGIN:
            return hits, np.where(hits > 0, hits, weight)
        if hits[cursor] == 0:
            hits[cursor] = weight


def survey(adj, dist, reports):
    ledger = (prepare.prepare("A", "A", extra=lm.ORIGIN).reserve2 - 6).tolist()
    stream = lm.attempts(Random(lm.SEED), adj, ledger)
    rates = [echo.D * echo.Z**h for h in range(3)]
    n = 2 * lm.BLOCK
    hit, w = (
        np.array(a) for a in zip(*(one(stream, rates) for _ in range(n)), strict=True)
    )
    assert np.all(np.isfinite(w)) and w.min() > 0
    for block, summary in enumerate(reports["blocks"]):
        for t in lm.TARGET:
            flags = hit[block * lm.BLOCK : (block + 1) * lm.BLOCK, t]
            assert np.count_nonzero(flags) == summary["measurements"][str(t)]["hits"]
    # Keep within-report covariances across all receivers.
    rates, estimates = [], np.zeros(6)
    fluct = np.zeros((n, 6))
    for k in range(1, 6):
        shell = dist[lm.ORIGIN] == k
        x, y = (u[:, shell].mean(axis=1) for u in (hit, w))
        f = x.mean() / y.mean()
        rates.append(
            dict(size=int(shell.sum()), exposure=float(y.mean()), rate=float(f))
        )
        estimates[k] = 1 / (3 * f)
        fluct[:, k] = -estimates[k] * (x - f * y) / x.mean()
    potential = (estimates[::-1] - estimates) / 2
    residual = (fluct[:, ::-1] - fluct) / 2
    rms = np.linalg.norm(residual, axis=0) / n
    return dict(
        rates=rates,
        resistance=estimates.tolist(),
        profile=potential.tolist(),
        rms=rms.tolist(),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    adj = lm.contacts()
    dist = distances(adj)
    cost, time = forecasts(adj, dist)
    exact = [(a - b) / 2 for a, b in zip(cost[::-1], cost, strict=True)]
    sample = survey(adj, dist, lm.verify())
    # Work measurements are opened only after the neutral calculation.
    bills = dipole.verify()
    assert list(map(str, exact)) == bills["work_potential"]
    cases = bills["probes"]
    contrasts = []
    for k, (a, b) in enumerate(cases["order"]):
        measured = (
            sum(Q(r["costs"][k][0] - r["costs"][k][1], 4) for r in cases["routes"]) / 6
        )
        assert measured == exact[dist[13, a]] - exact[dist[13, b]]
        contrasts.append(str(measured))
    single = weigh.verify()["cases"]["AA"]["active"]["A"]
    near = Q(weigh.credit(single["plus"]) - weigh.credit(single["minus"]), 4)
    assert near == 1 and abs(near) != cost[1]
    return dict(
        detector_rate=str(R),
        max_mean_steps=time,
        distances_from_5=dist[lm.ORIGIN].tolist(),
        resistance=list(map(str, cost)),
        profile=list(map(str, exact)),
        sample=sample,
        equal_route_contrasts=contrasts,
        direct_01_contrast=str(near),
        direct_01_irrotational=str(cost[1]),
    )


def verify():
    actual = collect()
    if not same(actual, json.loads(OUT.read_text())):
        raise ValueError("Neutral profile readings changed")
    return actual


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
