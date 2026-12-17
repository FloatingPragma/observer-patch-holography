"""Equal travel cost or equal whole price with identical terminal signals."""

import json
from collections import Counter
from functools import cache
from math import log, sqrt
from pathlib import Path

import numpy as np

from ...research.holography.common.settled.scatter import redistribution as src

echo = src.echo
path = src.path
N = 1 << 22
SEED = 202612171348
OUT = Path(__file__).with_suffix(".json")
INSERT = {"centre": (7, 29), "plus": (20, 6)}
CX = 3
ROLES = ("travel", "inclusive")


def schedule(name, role):
    first, second = INSERT[name]
    a = 2 if role == "travel" else 0
    assert role in ROLES
    counts = {first: 4 * a, second: 4 * (7 - a)}
    word = src.radii.BALANCED[name]
    assert len(word) == 54
    seq = []
    for n, k in enumerate(word, start=1):
        seq.append(k)
        seq.extend([CX] * counts.get(n, 0))
    assert len(seq) == 82 and Counter(seq) == Counter(word) + Counter({CX: 28})
    return seq


@cache
def meter(k):
    """Record absence elsewhere, route the remaining two seats onto A,C and read X."""
    i, j = [path.HOMES.index(x) for x in path.EDGES[k]]
    mask = np.diag([int(h in (i, j)) for h in range(8)])
    moves = ()
    if i != 2:
        moves = path.visit(i, 2) * 2
        if j == 2:
            j = i
    if j != 3:
        moves += path.visit(j, 3) * 2
    analysis, plus, minus = path.sky.analysis(2, "X")
    v = path.walk(moves + analysis) @ mask
    even = v[plus].conj().T @ v[plus]
    odd = v[minus].conj().T @ v[minus]
    src.d.close(even + odd, mask)
    src.d.close(2 * echo.K * odd, echo.ph.gen((k,)) - echo.ph.E * echo.ph.I)
    return echo.ph.I - mask, even, odd


def programs(name, role):
    steps = echo.packed(schedule(name, role))
    start = echo.basis(echo.COMPLEMENT)
    price, arrive = echo.budget(steps, start)
    _, old = echo.budget(echo.packed(src.radii.BALANCED[name]), start)
    src.d.close(arrive, old)
    value = np.array([19, 19, 19] if role == "travel" else [17, 17, 19])
    src.d.close(np.diag(price), value)
    cost, delivered = echo.budget([echo.LEFT, echo.RIGHT], arrive)
    src.d.close(cost, 2 * echo.ACTIVE)
    src.d.close(
        echo.strip(echo.ph.reverse(src.radii.BALANCED[name])) @ delivered,
        start @ np.diag([-1j, -1j, 1]),
    )
    v = start
    rows = []
    for n, step in enumerate(steps + [echo.LEFT, echo.RIGHT], 1):
        for k in step:
            raw = np.array(
                [(v.conj().T @ effect @ v).diagonal().real for effect in meter(k)]
            ).T
            src.d.close(raw.sum(axis=1), np.ones(3))
            assert raw.min() > -1e-12
            rows.append((n, k, np.round(abs(raw), 12)))
        v = echo.pulse(step) @ v
    src.d.close(delivered, v)
    return rows


def sample(rng, name, role):
    sequence = programs(name, role)
    reports = []
    for n, k, probs in sequence:
        # Each question has its own copies, even on the same appointment.
        counts = [rng.multinomial(N, p).tolist() for p in probs]
        reports.append([n, k, counts])
    odd = np.array([r[2] for r in reports])[:, :, 2]

    def estimate(portion):
        price = 2 * portion.sum(0) / N
        return {"price": price.tolist(), "slope": float(price[:2].mean() - price[2])}

    return {
        "readings": reports,
        "travel": estimate(odd[:82]),
        "interval": estimate(odd[82:]),
        "inclusive": estimate(odd),
    }


def run():
    registration = src.d.check()
    rng = np.random.default_rng(SEED)
    rows = {name: {r: sample(rng, name, r) for r in ROLES} for name in INSERT}
    offers = N * 86 * 3 * 4
    return {
        "manifest": registration["manifest"],
        "extract": registration["extract"],
        "homes": path.HOMES,
        "seed": SEED,
        "copies": N,
        "offers": offers,
        "stock_failures": int(
            rng.negative_binomial(offers, registration["opening_ready_first_pass"])
        ),
        "encoding_failures": int(rng.negative_binomial(offers, 0.5)),
        "price_half_width": sqrt(2 * 86 * log(72 / 1e-8) / N) + 1e-8,
        "experiments": rows,
    }


if __name__ == "__main__":
    print(json.dumps(run(), separators=(",", ":")))
