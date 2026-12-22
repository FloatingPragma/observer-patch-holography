"""Infer a spatial response from address-labelled ready marks before reading any captures."""

from functools import cache
import gzip
from hashlib import sha256
import json
from math import ceil, exp, log, sqrt
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.candidate_laws.duet.openwave.calorimeter import audit
from model.candidate_laws.duet.experiments.duet_paid import predict, read, weigh

BASE = Path(__file__).parent
P0 = exp((3 + sqrt(5) - 6) / 32)
MENU = (0, 1, 2, 16)
SPLITS = (0, 4, 8)


@cache
def book():
    edges, faces, *_ = audit.layout()
    assert all(f == sorted(f) and len(f) == 5 for f in faces)
    assert all(sum(h in f for f in faces) == 3 for h in range(20))
    return edges, faces


def counts(surveys, blocks=3):
    """No receipts, prices or outcomes supplied. Each comparison gives five marks."""
    masks = np.asarray(surveys)
    if (
        blocks not in (2, 3)
        or masks.shape != (blocks * 1536, 12)
        or masks.dtype.kind not in "iu"
        or np.any((masks < 0) | (masks > 31))
    ):
        raise ValueError("Invalid local answers")
    hits = np.zeros(20, int)
    for j, homes in enumerate(book()[1]):
        hits[homes] += ((masks[:, j, None] >> np.arange(5)) & 1).sum(axis=0)
    return hits.tolist(), 3 * len(surveys)


def identify(k, n):
    tail = 0.01 / (2 * 8 * 20)
    lo = float(beta.ppf(tail, k, n - k + 1)) if k else 0.0
    hi = float(beta.isf(tail, k + 1, n - k)) if k < n else 1.0

    def likelihood(d):
        p = P0 * exp(-d / 64)
        return k * log(p) + (n - k) * log(1 - p)

    modes = [d for d in MENU if lo <= P0 * exp(-d / 64) <= hi]
    # Also report all integers without the menu. A null upper endpoint is unbounded.
    first = max(0, ceil(-64 * log(hi / P0) - 1e-10))
    last = int(-64 * log(lo / P0) + 1e-10) if lo else None
    if lo > P0:
        last = -1
    return dict(
        interval=[lo, hi],
        allowed=modes,
        grid=[first, last],
        chosen=max(MENU, key=likelihood),
    )


def response(rates, split):
    """Solve the 20-home recurrence, then include all five output slots."""
    values = np.asarray(rates)
    if values.shape != (20,) or not np.all(np.isfinite(values)) or min(values) <= 0:
        raise ValueError("No positive calibration")
    weights = predict.response(5, -64 * np.log(values), split).sum(axis=1)
    if min(weights) <= 0:
        raise ValueError("Zero-probability address requires explicit scoring")
    return weights / weights.sum()


def forecast(surveys, blocks=3):
    hits, n = counts(surveys, blocks)
    ranges = [identify(k, n) for k in hits]
    profile = [p["chosen"] for p in ranges]
    clock = np.exp(-np.asarray(profile) / 64)
    if not hits[5]:
        raise ValueError("No marks at reference clock")
    raw = np.array(hits) / hits[5]
    rates = {
        "menu": clock,
        "direct": raw,
        "flat": np.ones(20),
        "mean": np.full(20, clock.mean()),
        "direct_mean": np.full(20, raw.mean()),
    }
    predictions = {s: {key: response(v, s) for key, v in rates.items()} for s in SPLITS}
    return dict(hits=hits, trials=n, ranges=ranges), predictions


def opening(name, prep):
    """Separate audit and truth used for controls only."""
    prices = prep["prices"]
    if name in ("AA", "AB", "BA", "BB"):
        assert prep["start"] == [6 + int(h == 5) for h in range(20)]
        free, writing, edge, paid = read.source(prep["offers"])
        assert edge == read.LOCATIONS[name[0]] and paid == read.LOCATIONS[name[1]]
        assert prices == [6 + a for a in free]
    else:
        assert len(prices) == 20 and prices == prep["start"] and prep["offers"] == []
        free = [q - 6 for q in prices]
        assert free[5] == 1
        if name in ("A2", "B2"):
            assert free == [
                2 * int(h in read.LOCATIONS[name[0]]) + int(h == 5) for h in range(20)
            ]
        else:
            assert sorted(free) == [0] * 15 + [1] * 4 + [16 if name == "strong" else 1]
        writing = [0] * 20
        edge = None
    free[5] -= 1
    assert min(free) >= 0 and free[5] == 0
    return np.array(free), np.array(writing), edge


def verify_return(prices, edge, shot):
    _, h, slot, path = shot
    assert 0 <= h < 20 and 0 <= slot < 5
    start = prices
    prices = prices.copy()
    prices[5] -= 1
    prices[h] += 1
    waits = 0
    adj = predict.contacts()[0]
    dist = weigh.hops(5)
    assert len(path) == dist[h]

    def expected(i, j):
        return [1, 1, prices[i], prices[j], int((i, j) == edge)]

    for kind, a, b, before, answers, after in path:
        assert kind == "transferred" and a == h and prices[a] > 6
        assert b == min(v for v in adj[a] if dist[v] < dist[a])
        i, j = sorted((a, b))
        assert before == expected(i, j)
        read.approved(answers)
        waits += len(answers) - 1
        prices[a] -= 1
        prices[b] += 1
        assert after == expected(i, j)
        h = b
    assert h == 5 and prices == start
    return len(path), waits


def evaluate(rows):
    assert [r[0] for r in rows] == [
        "AA",
        "AB",
        "BA",
        "BB",
        "A2",
        "B2",
        "four",
        "strong",
    ]
    panels = []
    scores = []
    later = []
    for name, prep, groups in rows:
        assert [s for s, _ in groups] == list(SPLITS)
        # A separate chronological check. Exclude even the face readings of the last block.
        early, ahead = forecast(
            [r[0] for _, shots in groups[:2] for r in shots], blocks=2
        )
        data, expected = forecast([r[0] for _, shots in groups for r in shots])
        free, writing, edge = opening(name, prep)
        truth = free + writing
        data.update(setting=name, truth=truth.tolist())
        panels.append(data)
        for s, shots in groups:
            assert len(shots) == 1536
            forecasts = expected[s]
            forecasts["native"] = response(np.exp(-free / 32), s)
            forecasts["exact"] = response(np.exp(-truth / 64), s)
            costs = [verify_return(prep["prices"], edge, r) for r in shots]
            targets = np.bincount([r[1] for r in shots], minlength=20)
            if s == 8:
                prior = {
                    key: float(targets @ np.log(p / forecasts["exact"]))
                    for key, p in ahead[s].items()
                }
                later.append(
                    dict(
                        setting=name,
                        hits=early["hits"],
                        chosen=[r["chosen"] for r in early["ranges"]],
                        gains=prior,
                    )
                )
            # Scores relative to the exact forecast. Keep empirical wins as well as losses.
            gains = {
                key: float(targets @ np.log(p / forecasts["exact"]))
                for key, p in forecasts.items()
            }
            scores.append(
                dict(
                    setting=name,
                    split=s,
                    arrivals=targets.tolist(),
                    hops=sum(p[0] for p in costs),
                    waits=sum(p[1] for p in costs),
                    gains=gains,
                )
            )
    summed = {key: sum(r["gains"][key] for r in scores) for key in scores[0]["gains"]}
    return dict(panels=panels, scores=scores, summed=summed, later=later)


def report():
    raw = gzip.decompress((BASE / "records.json.gz").read_bytes())
    return dict(sha256=sha256(raw).hexdigest(), **evaluate(json.loads(raw)))


def main():
    if not __debug__:
        raise RuntimeError("Enable custody checks")
    result = json.loads(json.dumps(report(), allow_nan=False))
    path = BASE / "results.json"
    if path.exists():
        read.compare(result, json.loads(path.read_bytes()))
    else:
        with path.open("x", encoding="utf-8", newline="\n") as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write("\n")
    for p in result["panels"]:
        print(
            p["setting"],
            [
                (h, r["allowed"], r["grid"], r["chosen"], t)
                for h, (r, t) in enumerate(zip(p["ranges"], p["truth"]))
                if r["allowed"] != [t] or r["grid"] != [t, t] or r["chosen"] != t or t
            ],
        )
    for s in result["scores"]:
        print(s["setting"], s["split"], {k: round(v, 3) for k, v in s["gains"].items()})
    print(result["summed"])
    print(
        "earlier clocks",
        {
            k: sum(r["gains"][k] for r in result["later"])
            for k in result["later"][0]["gains"]
        },
    )
    print({k: sum(r[k] for r in result["scores"]) for k in ("hops", "waits")})


if __name__ == "__main__":
    main()
