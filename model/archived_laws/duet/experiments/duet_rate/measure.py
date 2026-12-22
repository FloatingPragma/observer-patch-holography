"""Recover the rest coefficient from two counts and compare with long flights."""

from base64 import b64decode
import gzip
from hashlib import sha256
import json
from math import exp, sqrt
from pathlib import Path

import numpy as np
from scipy.stats import beta

from . import forecast
from model.candidate_laws.duet.experiments.duet_paid import predict, read, weigh

BASE = Path(__file__).parent
C = exp((3 + sqrt(5) - 14) / 64)


def observe(odd, crossing, tests):
    """No clock input. Conditional on the number of non-even results."""
    if min(odd, crossing) < 0:
        raise ValueError("Invalid count")
    result = dict(odd=odd, crossing=crossing)
    if not odd + crossing:
        return dict(**result, estimate=None, interval=[0.0, None])
    tail = 0.01 / (2 * tests)
    lower = beta.ppf(tail, odd, crossing + 1) if odd else 0.0
    upper = beta.isf(tail, odd + 1, crossing) if crossing else 1.0

    def ratio(p):
        return 2 * sqrt(p / (1 - p)) if p < 1 else None

    return dict(
        **result,
        estimate=2 * sqrt(odd / crossing) if crossing else None,
        interval=[ratio(lower), ratio(upper)]
    )


def transfer(prices, edge, row, start, end):
    status, a, b, before, answers, after = row
    assert (status, a, b) == ("transferred", start, end) and prices[a] > 6
    i, j = sorted((a, b))
    assert j in predict.contacts()[0][i]
    written = int((i, j) == edge)
    assert before == [1, 1, prices[i], prices[j], written]
    read.approved(answers)
    prices[a] -= 1
    prices[b] += 1
    assert after == [1, 1, prices[i], prices[j], written]
    return len(answers) - 1


def route(prices, edge, rows, a, b):
    dist = weigh.hops(b)
    assert len(rows) == dist[a]
    waits = 0
    for row in rows:
        nxt = min(i for i in predict.contacts()[0][a] if dist[i] < dist[a])
        waits += transfer(prices, edge, row, a, int(nxt))
        a = int(nxt)
    assert a == b
    return waits


def audit(rows):
    assert [(r[0], r[1]) for r in rows[:3]] == [("AA", 5), ("AB", 0), ("AA", 0)]
    assert len(rows) == 4 and rows[-1][0] == "strong"
    counts = []
    for name, h, prep, before, prices, groups, after in rows:
        free, writing, edge = forecast.opening(name, prep)
        if name == "strong":
            assert free[h] == 16
        ledger = prep["prices"].copy()
        route(ledger, edge, before, 5, h)
        assert ledger == prices and ledger[h] > 6
        assert [s for s, *_ in groups] == list(forecast.SPLITS)
        adj = predict.contacts()[0]
        for s, encoded, payments in groups:
            capture = np.frombuffer(b64decode(encoded, validate=True), dtype="u1")
            assert capture.shape == (2**20,) and capture.max() < 100
            target = capture // 5
            slot = capture % 5
            remote = target != h
            assert np.array_equal(remote, slot < 3)
            assert np.all(adj[target[remote], slot[remote]] == h)
            # Idle returns debit and deposit at h. Only crossings require a packet.
            waits = 0
            for row, i in zip(payments, target[remote], strict=True):
                sender = int(i)
                ledger[h] -= 1
                ledger[sender] += 1
                waits += transfer(ledger, edge, row, sender, h)
                assert ledger == prices
            reading = observe(int((slot == 4).sum()), int(remote.sum()), 12)
            counts.append(dict(setting=name, home=h, split=s, waits=waits, **reading))
        route(ledger, edge, after, h, 5)
        assert ledger == prep["prices"]
    return counts


def field(rates, ratio):
    """Local-rate congruence with the normalized graph Laplacian."""
    adj = predict.contacts()[0]
    laplace = np.eye(20)
    laplace[np.arange(20)[:, None], adj] = -1 / 3
    r = np.asarray(rates)
    return (
        (C / 16) ** 2 * r[:, None] * (2 * laplace + ratio**2 * np.eye(20)) * r[None, :]
    )


def address(rates, ratio, n=1536):
    """Compute amplitudes by a direct second-order recurrence. Keep all channels."""
    d = np.eye(20) - field(rates, ratio) / 2
    hop = np.asarray(rates) * C / 16
    odd = hop * ratio / 2
    v = np.column_stack([hop / sqrt(3)] * 3 + [np.sqrt(1 - hop**2 - odd**2), odd])
    a, b = np.zeros(20), np.eye(20)[5]
    for _ in range(n - 1):
        a, b = b, 2 * d @ b - a
    outgoing = v * b[:, None]
    outgoing[:, :3] = outgoing[:, :3].ravel()[predict.contacts()[1]]
    outgoing[:, 4] *= -1
    prob = ((outgoing - v * a[:, None]) ** 2).sum(axis=1)
    if abs(prob.sum() - 1) > 2e-8 or min(prob) <= 0:
        raise ValueError("Degenerate forecast")
    return prob / prob.sum()


def score(pooled, flights):
    values = [item["estimate"] for item in pooled]
    if any(v is None for v in values):
        return None
    by_setting = {
        p["setting"]: np.exp(-np.array([r["chosen"] for r in p["ranges"]]) / 64)
        for p in flights["panels"]
    }
    scores = []
    for item in flights["scores"]:
        name, s = item["setting"], item["split"]
        r = by_setting[name]
        gap = values[forecast.SPLITS.index(s)]
        predicted = address(r, gap)
        reverse = values[{0: 0, 4: 2, 8: 1}[s]]
        alternatives = {
            "zero": address(r, 0.0),
            "reversed": address(r, reverse),
            "nominal": forecast.response(r, s),
        }
        scores.append(
            dict(
                setting=name,
                split=s,
                gains={
                    name: float(np.dot(item["arrivals"], np.log(predicted / p)))
                    for name, p in alternatives.items()
                },
            )
        )
    return scores


def report():
    raw = gzip.decompress((BASE / "local.json.gz").read_bytes())
    counts = audit(json.loads(raw))
    pooled = []
    for s in forecast.SPLITS:
        select = [item for item in counts if item["split"] == s]
        pooled.append(
            dict(
                split=s,
                **observe(
                    sum(r["odd"] for r in select), sum(r["crossing"] for r in select), 3
                )
            )
        )
    scores = score(pooled, json.loads((BASE / "results.json").read_bytes()))
    return dict(
        sha256=sha256(raw).hexdigest(), counts=counts, pooled=pooled, scores=scores
    )


def main():
    if not __debug__:
        raise RuntimeError("Enable custody checks")
    result = json.loads(json.dumps(report(), allow_nan=False))
    path = BASE / "measured.json"
    if path.exists():
        read.compare(result, json.loads(path.read_bytes()))
    else:
        with path.open("x", encoding="utf-8", newline="\n") as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write("\n")
    for item in result["counts"] + result["pooled"]:
        print(item)
    if result["scores"]:
        for s in forecast.SPLITS:
            print(
                s,
                {
                    k: sum(r["gains"][k] for r in result["scores"] if r["split"] == s)
                    for k in ("zero", "reversed", "nominal")
                },
            )


if __name__ == "__main__":
    main()
