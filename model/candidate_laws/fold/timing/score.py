"""Read the blind count sets first. Reveal the second register afterwards."""

from math import log, sqrt
import json
from .panels import ANGLES, HERE


def forecast(turns, arm):
    c, s = ANGLES[arm]
    x, y = type(c)(1), type(c)(0)
    for _ in range(turns):
        x, y = c * x - s * y, s * x + c * y
    return (1 + x) / 2, (1 + y) / 2


def first_only(counts):
    """Two (minus,plus) counts in X,Y order. Neither labels nor second readings."""

    def weight(turns):
        likelihood = 1
        for p, (minus, plus) in zip(forecast(turns, 0), counts, strict=True):
            likelihood *= p**plus * (1 - p) ** minus
        return likelihood

    values = [weight(k) for k in range(5)]
    best = max(values)
    if not best:
        raise ValueError("No compatible count")
    return [k for k, w in enumerate(values) if 40000 * w >= best]


def interval(minus, plus):
    n = plus + minus
    if n == 0:
        return 0, 1
    eps = sqrt(log(4000) / (2 * n))
    return max(0, plus / n - eps), min(1, plus / n + eps)


def marginal(rows, arm):
    return tuple(
        tuple(
            sum(row[-1] for row in rows if row[1] == axis and row[arm + 2] == sign)
            for sign in (-1, 1)
        )
        for axis in (0, 1)
    )


def evaluate(rows):
    groups = [[r for r in rows if r[0] == k] for k in range(5)]
    first = [marginal(g, 0) for g in groups]
    retained = [first_only(table) for table in first]
    second = [marginal(g, 1) for g in groups]
    limits = [tuple(interval(*pair) for pair in table) for table in second]
    common = [
        max(b[axis][0] for b in limits) <= min(b[axis][1] for b in limits)
        for axis in (0, 1)
    ]
    compatible = [
        [
            k
            for k in range(5)
            if all(
                lo <= p <= hi
                for (lo, hi), p in zip(bounds, forecast(k, 1), strict=True)
            )
        ]
        for bounds in limits
    ]
    return list(zip(first, retained, second, compatible, strict=True)), common


def report(path):
    data = dict(map(json.loads, path.read_text().splitlines()))
    for size in (20, 80):
        print(size, data[f"{size}/echo"]["counts"])
        result, common = evaluate(data[f"{size}/hands"]["counts"])
        print("common X,Y", common)
        for k, r in enumerate(result):
            print(k, *r)


if __name__ == "__main__":
    report(HERE / "counts.jsonl")
