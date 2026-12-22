"""Independent replay of waiting.json from home 1279's delivered records.

Use the same four archive arguments as waiting.py. No cached arrival tables,
fitted code, or forward propagation. Verify the supplied coordinate certificates
and recompute all forecasts using integer square roots and binary searches.
"""

from bisect import bisect_left
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import isqrt
from pathlib import Path
import sys

import numpy as np

from . import audit_timing, surveys

HERE = Path(__file__).parent
HOMES = audit_timing.HOMES
STATIONS = range(len(HOMES))
DIRECTIONS = tuple(permutations(STATIONS, 2))
SCALE = 200000
TRAIN = 500


def backward(info, tape, end):
    if "seed" in info or info["passes"] < end:
        raise ValueError("expected a complete survey through the test window")
    adjacent = audit_timing.near(info["faces"])
    first = np.full((len(adjacent), len(HOMES)), end + 1, dtype="<i2")
    result = np.empty((end, len(HOMES), len(HOMES)), dtype="<i2")
    for label in range(end, 0, -1):
        for i, home in enumerate(HOMES):
            first[home, i] = label
            result[label - 1, i] = first[home]
        if label > 1:
            audit_timing.reverse(first, tape["lab"][label - 1].tolist(), adjacent)
    assert (np.diff(result, axis=0) >= 0).all()
    labels = np.arange(1, end + 1)
    assert (result.diagonal(axis1=1, axis2=2) == labels[:, None]).all()
    assert (result >= labels[:, None, None]).all()
    return result


def verify_limits(training, fit, seed):
    """Verify lag bounds and minimality independently of the fitting routine."""
    fast, slow = {}, {}
    for i, j in product(STATIONS, repeat=2):
        readings = list(enumerate(training[:, i, j].tolist(), 1))
        fast[i, j] = min(m - n for n, m in readings if m <= TRAIN)
        slow[i, j] = max(m - n for n, m in readings)  # Includes 501−n when censored.
        assert fit["small"][i][j] == fast[i, j]
        assert fit["large"][i][j] == slow[i, j]
    assert fit["directed"] == max(slow[p] - fast[p] for p in DIRECTIONS)
    upper = {p: min(fast[p], fast[p[::-1]]) for p in DIRECTIONS}
    lag = {p: max(slow[p], slow[p[::-1]]) for p in DIRECTIONS}
    assert fit["reciprocal"] == max(lag[p] - upper[p] for p in DIRECTIONS)
    line, plane, space = fit["models"]
    # Try one less wait. In every linear order at least one triple i,j,k
    # would have d_ij + d_jk > upper_ik, even allowing coincident stations.
    lower = {p: max(0, lag[p] - line["wait"]) for p in DIRECTIONS}
    for order in permutations(STATIONS):
        assert any(
            lower[i, j] + lower[j, k] >= upper[i, k] > 0
            for i, j, k in combinations(order, 3)
        )
    # At one less wait, the putative negative squared norm of the weighted
    # sum of positions is strictly positive (the weights sum to zero).
    assert plane["wait"] == space["wait"]
    weights = (-5, -5, 0, 4, 6) if seed == "919006" else (-1, -1, 0, 1, 1)
    bound = 0
    for i, j in combinations(STATIONS, 2):
        w = weights[i] * weights[j]
        d = max(0, lag[i, j] - space["wait"]) if w > 0 else upper[i, j]
        bound += w * d * d
    assert sum(weights) == 0 and bound > 0
    return fast, slow


def radii(model, dimension):
    """Least integer optical span reaching each station in 1/SCALE units."""
    assert model["dimension"] == dimension
    points = model["coordinates"]
    assert len(points) == len(HOMES) and points[0] == [0] * dimension
    assert all(len(p) == dimension and all(type(x) is int for x in p) for p in points)
    assert type(model["wait"]) is int and model["wait"] >= 0
    # Fraction-free elimination checks full affine span over the rationals.
    rows = points[1:]
    for col in range(dimension):
        pivot = next(r for r in rows if r[col])
        rows = [
            [pivot[col] * x - r[col] * y for x, y in zip(r, pivot, strict=True)]
            for r in rows
            if r is not pivot
        ]
    result = {}
    for i, j in DIRECTIONS:
        d2 = sum((x - y) ** 2 for x, y in zip(points[i], points[j], strict=True))
        assert d2 > 0
        result[i, j] = 1 + isqrt(d2 - 1)
    return result


def score(table, start, end, interval):
    complete = early = late = censored = excluded = width = 0
    max_early = max_late = 0
    for n in range(start, end + 1):
        for i, j in DIRECTIONS:
            m = int(table[n - 1, i, j])
            lo, hi = interval(n, (i, j))
            assert n <= lo <= hi
            width += hi - lo + 1
            if m > end:
                censored += 1
                excluded += int(hi <= end)
                continue
            complete += 1
            early += int(m < lo)
            late += int(m > hi)
            max_early = max(max_early, lo - m)
            max_late = max(max_late, m - hi)
    return dict(
        complete=complete,
        early=early,
        late=late,
        max_early=max_early,
        max_late=max_late,
        censored=censored,
        excluded=excluded,
        mean_width=width / (complete + censored),
    )


def predict(radius, wait, sign):
    optical = [n * (SCALE + sign * n) for n in range(2001)]
    assert all(a < b for a, b in zip(optical, optical[1:]))

    def window(n, pair):
        target = optical[n] + radius[pair]
        m = bisect_left(optical, target, lo=n)
        assert optical[m - 1] < target <= optical[m]
        return m, m + wait

    return window


def run(*roots):
    report = json.loads((HERE / "waiting.json").read_bytes())
    timing = json.loads((HERE / "timing.json").read_bytes())
    assert report["plan"] == sha256((HERE / "WAIT_PLAN.md").read_bytes()).hexdigest()
    assert report["scale"] == SCALE and tuple(report["homes"]) == HOMES
    assert tuple(report["histories"]) == audit_timing.SEEDS
    for seed, root in zip(audit_timing.SEEDS, roots, strict=True):
        item = report["histories"][seed]
        prior = timing["histories"][seed]
        end = TRAIN if seed == "818010" else 900
        info, tape, digest = surveys.open_survey(root, 1279)
        assert digest == item["manifest"] == prior["manifest"]
        table = backward(info, tape, end)
        del info, tape
        assert sha256(table.tobytes()).hexdigest() == item["table"]
        training = np.minimum(table[:TRAIN], TRAIN + 1)
        assert sha256(training.tobytes()).hexdigest() == prior["table"]
        fast, slow = verify_limits(training, item["fit"], seed)
        forecasts = {
            "previous": lambda n, p, fast=fast, slow=slow: (n + fast[p], n + slow[p])
        }
        for d, model in enumerate(item["fit"]["models"], 1):
            radius = radii(model, d)
            forecasts[f"{d}_static"] = predict(radius, model["wait"], 0)
            if d == 3:
                forecasts["3_growing"] = predict(radius, model["wait"], -1)
                forecasts["3_shrinking"] = predict(radius, model["wait"], 1)
        assert ("later" in item) == (end > TRAIN)
        for key, start, stop in (("training", 1, TRAIN), ("later", TRAIN + 1, end)):
            if start > stop:
                continue
            assert item[key].keys() == forecasts.keys()
            for name, forecast in forecasts.items():
                row = score(table, start, stop, forecast)
                assert row == item[key][name], (seed, key, name, row)
                if key == "training" and name.endswith("_static"):
                    assert row["early"] == row["late"] == row["excluded"] == 0
        print(
            seed,
            "1279 matched both hashes, chart minima and all six forecast counts",
            f"through close {end}",
            flush=True,
        )


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
