"""Bound the energy with local store, sign and load records on the forward trial."""

from math import asin, log1p, sqrt

import numpy as np
from scipy.stats import beta

from ..internal_charge.balance import clock


def interval(hits, n, risk, tolerance=1e-10):
    """Two-sided exact binomial limits plus a margin for the computed probabilities."""
    if not 0 <= hits <= n or n < 1 or not 0 < risk < 1:
        raise ValueError("Invalid binary counts")
    lo = 0 if hits == 0 else beta.ppf(risk/2, hits, n-hits+1)
    hi = 1 if hits == n else beta.isf(risk/2, hits+1, n-hits)
    return max(0., float(lo)-tolerance), min(1., float(hi)+tolerance)


def infer(records):
    """Read the balanced transfer in units of the independently timed neutral contact."""
    p = np.asarray(records)
    if (p.shape != (8, 2) or not np.all((0 <= p) & (p <= 1))
            or np.any(p[:, 0] > p[:, 1])):
        raise ValueError("Supply the clock and seven binary intervals")
    timing, fine, move, rest, plus, minus, vacancy, outside = p
    if rest[0] <= 0 or max(vacancy[1], outside[1]) >= 1:
        raise ValueError("Unresolved occupation certificate")
    g = tuple(asin(sqrt(x)) for x in timing)
    defects = -log1p(-vacancy[1])-log1p(-outside[1])
    low = 4*fine[0]*move[0]+(minus[0]-plus[1])/256-7*defects
    high = 4*fine[1]*move[1]+(minus[1]-plus[0])/256
    if low <= 0:
        raise ValueError("Unresolved net work")
    return float(g[0]*low/rest[1]), float(g[1]*high/rest[0])


def sample(sweeps, trials=2_000_000, seed=311, risk=.01):
    """Protect every dial and both directions, including the choice of maximum."""
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    answer = {}
    count = sum(len(v["points"]) for v in sweeps.values())
    for name, run in sweeps.items():
        loads = [rng.binomial(trials, r["success"]) for r in run["points"]]
        peak = run["points"][int(np.argmax(loads))]
        flags = np.array([clock()[1][0], *peak["flags"]])
        guard = 1e-10
        if not np.all((-guard <= flags) & (flags <= 1+guard)):
            raise ValueError("Impossible meter reading")
        hits = rng.binomial(trials, np.clip(flags, 0, 1))
        ideal = infer(np.clip(np.column_stack([flags-guard, flags+guard]), 0, 1))
        ranges = [interval(k, trials, risk/(8*count)) for k in hits]
        answer[name] = dict(return_hits=loads, peak=peak["tick"], hits=hits.tolist(),
                            ideal=ideal, sampled=infer(ranges))
    return dict(records=answer, risk=risk, seed=seed, trials=trials)
