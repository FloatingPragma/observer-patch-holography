"""Checks on conditional draws. Inference reads observer 6 alone after selection."""

from collections import defaultdict
import json
from math import log, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.stats import binom, hypergeom

from model.candidate_laws.duet.receipts import same
from . import forecast, sample, turns

OUT = Path(__file__).with_suffix(".json")


def trial(rows, hit):
    return sum(r[-1] for r in rows if hit(r))


def frequency(k, n, prediction):
    return dict(
        k=k,
        n=n,
        observed=k / n,
        prediction=prediction,
        residual=(k - n * prediction) / sqrt(n * prediction * (1 - prediction)),
    )


def interval(k, n):
    """KL tail bound on a mean of independent binary probabilities, also unequal."""
    assert 0 < k < n
    p = k / n

    def limit(q):
        return k * log(p / q) + (n - k) * log((1 - p) / (1 - q)) - log(16 / 0.01)

    return [brentq(limit, 1e-12, p), brentq(limit, p, 1 - 1e-12)]


def slope(rows, cosine):
    """Only complete n, exit and terminal tags. Eliminate unknown entrance contrast."""
    x = []
    for early in (True, False):
        hist = np.zeros(40, int)
        k = 0
        for _, _, n, _, _, tag, _, _, count in rows:
            if n < 40 and (n <= 4) == early:
                hist[n] += count
                k += (tag == 4) * count
        total = int(hist.sum())
        lo, hi = interval(k, total)
        assert lo > 0.5
        x.append((hist / total, k / total, lo, hi))
    earlier, later = x

    def infer(q, p):
        ratio = (2 * q - 1) / (2 * p - 1)

        def f(z):
            powers = z ** np.arange(40)
            return later[0] @ powers / (earlier[0] @ powers) - ratio

        return brentq(f, 0.1, 2)

    rate = infer(later[1], earlier[1])
    lower, upper = infer(later[2], earlier[3]), infer(later[3], earlier[2])

    def exposure(z):
        return (1 / z - 1) / (1 - cosine)

    return dict(
        early=list(earlier[1:]),
        late=list(later[1:]),
        step=rate,
        bounds=[lower, upper],
        turns=exposure(rate),
        turns_bounds=[exposure(upper), exposure(lower)],
    )


def waiting(rows, h, source):
    """Conditional test of a tag law depending on ready count, sign and setting only."""
    _, first, step = forecast.factors(h, source, False)
    stats = defaultdict(lambda: np.zeros((2, 2), dtype=int))
    predicted = defaultdict(lambda: np.zeros(2))
    for _, s, n, _, bit, tag, _, ticks, count in rows:
        if n == 40:
            continue
        group = (s, bit, ticks)
        waited = int(ticks < n)
        stats[group][waited, int(tag != 4)] += count
        predicted[group][waited] += count * (1 - h["projection"] * first * step**n) / 2

    law = np.ones(1)
    expected = alternative = 0.0
    observed = 0
    for key, table in stats.items():
        total = int(table.sum())
        missing = int(table[:, 1].sum())
        group_size = int(table[1].sum())
        observed += int(table[1, 1])
        expected += missing * group_size / total
        pred = predicted[key]
        alternative += pred[1] - pred.sum() * group_size / total
        weights = hypergeom.pmf(
            np.arange(min(missing, group_size) + 1), total, missing, group_size
        )
        law = np.convolve(law, weights)
    assert abs(law.sum() - 1) < 1e-9
    return dict(
        n=int(sum(t.sum() for t in stats.values())),
        groups=len(stats),
        observed=observed,
        expected=expected,
        excess=observed - expected,
        predicted_excess=float(alternative),
        upper_tail=float(law[observed:].sum()),
    )


def direction(data):
    """One additional report from 15. The statistic vanishes for all misses."""
    model = turns.verify()["forecast"]["first"]
    signed = data["signed"]
    assert all(r[6] == 0 for r in signed if r[0] == 12)
    rows = [r for r in signed if r[0] == 10 and r[2:4] == [1, "strict"]]
    hits = sum(r[-1] for r in rows)
    plus, minus = (
        trial(rows, lambda r: r[5] != 4 and r[6] * (1 - 2 * r[4]) == k) for k in (1, -1)
    )
    n = 2 * data["per_panel"]
    predicted = model["signed"]
    se = sqrt((model["other_second"] - predicted**2) / n)
    return dict(
        plus=plus,
        minus=minus,
        hits=hits,
        launches=n,
        observed=(plus - minus) / n,
        prediction=predicted,
        se=se,
        erased_upper_tail=float(binom.sf(plus - 1, plus + minus, 0.5)),
    )


def collect(data, theory):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert data["face_columns"] == [
        "source",
        "sign",
        "n",
        "exit",
        "choice",
        "tag6",
        "face4",
        "ready6",
        "count",
    ]
    h = theory["hazards"]
    results = {}
    for source in (10, 12):
        all_rows = [r for r in data["face"] if r[0] == source]
        starts = 2 * data["per_panel"]
        assert sum(r[-1] for r in all_rows) == starts
        strict = [r for r in all_rows if r[3] == "strict"]
        results[str(source)] = arm = dict(wait=waiting(strict, h, source))
        for name in ("all", "without_face4"):
            retained = [r for r in strict if name == "all" or not r[6]]
            count = sum(r[-1] for r in retained)
            model = theory["panels"][str(source)][name]["pooled"]
            bins = {}
            for k, (lo, hi) in forecast.RANGES.items():
                rows = [
                    r for r in retained if lo <= r[2] and (hi is None or r[2] <= hi)
                ]
                total = sum(r[-1] for r in rows)
                hits = trial(rows, lambda r: r[5] == 4)
                bins[k] = dict(
                    tag4=frequency(hits, total, model[k]["tag4"]),
                    strict=frequency(total, starts, model[k]["strict"]),
                )
            arm[name] = dict(
                bins=bins,
                slope=slope(retained, h["cosine"]),
                setting=frequency(trial(retained, lambda r: r[4]), count, 0.5),
            )
    results["10"]["direction"] = direction(data)
    return results


def verify(data=None, theory=None):
    if data is None:
        data = json.loads(sample.OUT.read_text())
    if theory is None:
        theory = forecast.verify()
    result = collect(data, theory)
    assert same(result, json.loads(OUT.read_text()))
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        result = collect(json.loads(sample.OUT.read_text()), forecast.verify())
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        result = verify()
    for source, arm in result.items():
        print(source, arm["wait"])
        for k in ("all", "without_face4"):
            print(k, arm[k]["bins"]["all"], arm[k]["slope"])
