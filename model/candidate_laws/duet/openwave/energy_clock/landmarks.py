"""Two fixed recipients, consecutive returns and a clock-independent correction."""

from fractions import Fraction as Q
from itertools import product
import json
from math import sqrt
from pathlib import Path
from random import Random
import sys

import numpy as np

from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same
from . import bounds, echo, prepare

OUT = Path(__file__).with_suffix(".json")
ORIGIN = 5
TARGET = (19, 17)
EXPECTED = (Q(10, 19), Q(2, 7))
SEED = 202612220350
BLOCK = 4096
SCALE = 10**9


def contacts():
    _, inc, _ = prepare.graph()
    i, j = np.where(inc @ inc.T < 0)
    assert np.array_equal(i, np.repeat(np.arange(20), 3))
    assert prepare.antipodes()[ORIGIN] == TARGET[1]
    return j.reshape(20, 3).tolist()


def reference(adj, t, forecast):
    """Only the interior equations and boundary conditions enter the solve."""
    mat = np.eye(20) * 3
    for i, neighbours in enumerate(adj):
        mat[i, neighbours] -= 1
    mat[[ORIGIN, t]] = np.eye(20)[[ORIGIN, t]]
    proposed = np.linalg.solve(mat, np.eye(20)[t])
    v = [Q(float(x)).limit_denominator(10**5) for x in proposed]
    assert v[ORIGIN] == 0 and v[t] == 1
    for i, neighbours in enumerate(adj):
        mean = sum(v[j] for j in neighbours) / 3
        if i == ORIGIN:
            assert mean == forecast
        elif i != t:
            assert v[i] == mean
    return v


def envelope(adj, t):
    """Bound the raw flag with arbitrary mixtures of all ten local allocations."""
    triples = [a for a in product(range(3), repeat=3) if sum(a) <= 2]
    assert len(triples) == 10
    lo = np.array([[bounds.ready(k)[0] // 10**7 for k in a] for a in triples])
    hi = lo + 1
    assert lo.min() > 90_000_000 and hi.max() <= 100_000_000
    # Every intermediate product fits a signed 64-bit word.
    assert 3 * SCALE * 10**8 < np.iinfo(np.int64).max
    lower = np.zeros(20, dtype=np.int64)
    upper = np.full(20, SCALE, dtype=np.int64)
    lower[t], upper[ORIGIN] = SCALE, 0
    for _ in range(800):
        low = ((lower[adj] @ lo.T) // hi.sum(axis=1)).min(axis=1)
        high = -(((-upper[adj] @ hi.T) // lo.sum(axis=1)).min(axis=1))
        result = [int(low[ORIGIN]), int(high[ORIGIN])]
        lower = np.maximum(lower, low)
        upper = np.minimum(upper, high)
        lower[ORIGIN], upper[t] = 0, SCALE
        assert np.all(lower <= upper)
    return result


def attempts(rng, adj, ledger):
    """Skip offers that cannot change a price or give a marked donor-ready event."""
    rates = [echo.D * echo.Z**k for k in range(4)]
    while True:
        funded = [i for i, h in enumerate(ledger) if h]
        a = rng.choice(funded)
        b = rng.choice(adj[a])
        if rng.random() >= rates[ledger[a]]:
            continue
        h = ledger[b]
        paid = rng.random() < rates[h]
        if paid:
            ledger[a] -= 1
            ledger[b] += 1
        yield a, b, h, paid


def replay(tape):
    """Reinsert an initial projected word into both native writer preparations."""
    for writer in "AB":
        sim = prepare.prepare(writer, "A", extra=ORIGIN)
        for a, b, h, paid in tape:
            k = int(a > b)
            op = event(sim, tuple(sorted((a, b))), k, "reserve")
            assert sim.reserve2[a] > 6 and sim.reserve2[b] == 6 + h
            key = [0, 0]
            key[1 - k] = int(not paid)
            r, answers = sim.compare(op, Branch(key))
            assert r["choice"] == k
            assert r["outcome"] == ("transferred" if paid else "waiting")
            assert answers[k]["answer"] == "ready"
            assert abs(answers[1 - k]["probabilities"][0] - echo.D * echo.Z**h) < 1e-12


def report(stream, values, tape):
    """Measurements from the marked chain, keeping both targets on the same run."""
    cursor = ORIGIN
    hits = [0, 0]
    # Numerator correction and origin exposure, one per method.
    data = [[0.0, 0.0, 0.0, 0.0] for _ in TARGET]
    merges = steps = waits = 0
    while True:
        a, b, h, paid = next(stream)
        if tape is not None:
            tape.append([a, b, h, paid])
        if a != cursor:
            continue
        for i, t in enumerate(TARGET):
            if hits[i]:
                continue
            dv = values[i][b] - values[i][a]
            if a == ORIGIN:
                data[i][3] += 1
            if paid:
                w = echo.Z ** (-h)
                data[i][0] += (w - 1) * dv
                if a == ORIGIN:
                    data[i][1] += w
                hits[i] = int(b == t)
            else:
                data[i][2] += dv
        if not paid:
            waits += 1
            continue
        steps += 1
        merges += int(h > 0)
        cursor = b
        if cursor == ORIGIN:
            break
    for row, hit in zip(data, hits, strict=True):
        row[0] += hit
        row[2] += hit
    return hits, data, [steps, merges, waits]


def compare(numerator, exposure, forecast):
    residual = numerator - forecast * exposure
    ratio = float(numerator.sum() / exposure.sum())
    error = float(sqrt(residual @ residual) / exposure.sum())
    assert abs(ratio - forecast) < 5 * error
    return dict(ratio=ratio, rms=error)


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    adj = contacts()
    refs = [reference(adj, t, f) for t, f in zip(TARGET, EXPECTED, strict=True)]
    values = [list(map(float, v)) for v in refs]
    limits = [envelope(adj, t) for t in TARGET]
    assert limits[0][0] > limits[1][1]
    ledger = (prepare.prepare("A", "A", extra=ORIGIN).reserve2 - 6).tolist()
    stream = attempts(Random(SEED), adj, ledger)
    blocks = []
    tape = []
    for k in range(2):
        rows = [
            report(stream, values, tape if k == 0 and i == 0 else None)
            for i in range(BLOCK)
        ]
        hits, data, meta = (np.array(x) for x in zip(*rows, strict=True))
        assert ledger[ORIGIN] >= 1 and sum(ledger) == 3
        arm = {}
        for i, t in enumerate(TARGET):
            f = float(EXPECTED[i])
            a, b, c, d = data[:, i].T
            count = int(hits[:, i].sum())
            arm[str(t)] = dict(
                hits=count,
                raw=count / BLOCK,
                prices=compare(a, b, f),
                waits=compare(c, d, f),
            )
        steps, merges, waits = meta.sum(axis=0).tolist()
        blocks.append(dict(measurements=arm, steps=steps, merges=merges, waits=waits))
    replay(tape)
    switch = (
        blocks[0]["measurements"]["19"]["raw"] - blocks[1]["measurements"]["17"]["raw"]
    )
    assert switch > 0
    return dict(
        seed=SEED,
        reports_per_block=BLOCK,
        origin=ORIGIN,
        landmarks=list(TARGET),
        forecast=list(map(str, EXPECTED)),
        potentials=[list(map(str, v)) for v in refs],
        scale=SCALE,
        raw_bounds=limits,
        blocks=blocks,
        switched_drop=switch,
        first_report_native_replay=tape,
    )


def verify():
    actual = collect()
    if not same(actual, json.loads(OUT.read_text())):
        raise ValueError("Landmark readings changed")
    return actual


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
