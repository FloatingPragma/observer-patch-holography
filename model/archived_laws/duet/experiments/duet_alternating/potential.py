"""Predict the clock deficit from the count of launches and an absorbing contact."""

import gzip
from hashlib import sha256
import json
from math import exp, log
from pathlib import Path

import numpy as np

from model.candidate_laws.duet.experiments.duet_paid import predict
from model.candidate_laws.duet.experiments.duet_transit import decode, walk
from . import returns

BASE = Path(__file__).parent
M = 12288


def shell(adj, start):
    depth = {start: 0}
    queue = [start]
    for h in queue:
        for i in adj[h]:
            if int(i) not in depth:
                depth[int(i)] = depth[h] + 1
                queue.append(int(i))
    return np.array([depth[i] for i in range(20)])


def operator():
    adj = predict.contacts()[0]
    lap = np.eye(20)
    lap[np.arange(20)[:, None], adj] = -1 / 3
    live = np.arange(20) != 5
    g = np.zeros_like(lap)
    g[np.ix_(live, live)] = np.linalg.inv(lap[np.ix_(live, live)])
    bank = int(shell(adj, 5).argmax())
    target = np.eye(20)[bank] - np.eye(20)[5]
    np.testing.assert_allclose(lap @ g[bank], target, atol=2e-14, rtol=0)
    return adj, lap, g, bank


def exposure(n, g, bank):
    """Moment bounds for visits before first arrival at 5, over n launches."""
    result = []
    for mean, repeats in zip(g[bank], np.diag(g), strict=True):
        if not repeats or not n:
            result.append((0.0, 0.0))
            continue
        hit = mean / repeats
        stop = 1 / repeats
        assert 0 < hit <= 1 and 0 < stop < 1
        radius = -log(1 - stop)
        grid = radius * np.geomspace(1e-6, 0.999, 480)

        def bound(z):
            denominator = 1 - (1 - stop) * np.exp(z)
            log_mgf = np.log1p(hit * np.expm1(z) / denominator)
            return (n * log_mgf + log(2 * 40 / 0.01)) / z

        result.append((max(0.0, float(bound(-grid).max())), float(bound(grid).min())))
    return np.array(result)


def survey(counts, steps, d):
    p = decode.P * exp(-d / 64)
    q = decode.Q * exp(-d / 64)

    def visits(rate):
        return steps * (p - rate) / (p - q)

    bounds = [decode.interval(int(k), steps * M, 40) for k in counts]
    return visits(counts / (steps * M)), visits(np.array(bounds)[:, ::-1])


def audit(rows, bank, adj):
    visits = np.zeros(20, dtype=np.int64)
    distance = shell(adj, bank)
    payments = waits = 0
    for start, _, digest, journeys in rows:
        assert start == bank and len(bytes.fromhex(digest)) == 32
        for outward, back in journeys:
            h = bank
            for refund, records in enumerate((outward, back)):
                for j, answers in records:
                    assert j in adj[h] and answers[-1] == 3
                    assert all(code in (0, 1, 2) for code in answers[:-1])
                    if refund:
                        assert j == min(x for x in adj[h] if distance[x] < distance[h])
                    else:
                        assert h != 5
                        visits[h] += 1
                    h = j
                    payments += 1
                    waits += len(answers) - 1
                assert h == (bank if refund else 5)
    return visits, payments, waits


def panel(rows, d, triggers):
    adj, lap, g, bank = operator()
    n = sum(triggers)
    expected = n * g[bank]
    allowed = exposure(n, g, bank)
    assert [len(row[-1]) for row in rows] == triggers
    # The number of sweeps is shared. Only totals and survey sizes enter the clock reader.
    steps = sum(len(route) for row in rows for route, _ in row[-1])
    counts = np.sum([row[1] for row in rows], axis=0)
    estimate, bounds = survey(counts, steps, d)
    depth = shell(adj, bank)
    flux = []
    for radius in range(int(depth[5])):
        weights = (depth <= radius) @ lap
        extremes = weights[:, None] * bounds
        flux.append(
            [
                float(weights @ estimate),
                float(extremes.min(axis=1).sum()),
                float(extremes.max(axis=1).sum()),
            ]
        )
    visits, payments, waits = audit(rows, bank, adj)
    assert visits.sum() == steps
    uniform = steps / 20

    def included(values, box):
        return int(np.sum((box[:, 0] <= values) & (values <= box[:, 1])))

    return dict(
        background=d,
        bank=bank,
        launches=n,
        steps=steps,
        payments=payments,
        waits=waits,
        mean=expected.tolist(),
        prediction=allowed.tolist(),
        clock=estimate.tolist(),
        intervals=bounds.tolist(),
        visits=visits.tolist(),
        flux=flux,
        clock_coverage=included(visits, bounds),
        walk_coverage=included(visits, allowed),
        remote=int(np.sum((depth >= 2) & (bounds[:, 0] > 0))),
        uniform=included(uniform, bounds),
    )


def report():
    original = gzip.decompress((BASE / "receipts.json.gz").read_bytes())
    raw = gzip.decompress((BASE / "returns.json.gz").read_bytes())
    digest, rows = json.loads(raw)
    assert digest == sha256(original).hexdigest() and len(rows) == 12
    triggers = returns.count_triggers(original)
    cases = [
        panel(rows[i : i + 6], d, triggers[i : i + 6]) for i, d in ((0, 0), (6, 16))
    ]
    return dict(source=digest, sha256=sha256(raw).hexdigest(), cases=cases)


def save():
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    result = report()
    walk.save_result(BASE / "potential.json", result)
    for r in result["cases"]:
        print({k: v for k, v in r.items() if not isinstance(v, list)})
        print(np.round(np.array(r["flux"]) / r["launches"], 4))


if __name__ == "__main__":
    save()
