"""Test stationarity by two observed reports. Give an exact 40-report rival."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

S = run_path(str(Path(__file__).resolve().parent / "selection.py"))
U, B, W, D, E = range(5)


def test(doors, f, g, tour, changes, weights):
    e = doors[g].index(5)

    def mean(h):
        return sum(weights[v] * h(v) for v in tour)

    b = mean(lambda v: v[g] == e)
    x = mean(lambda v: changes[v, f][0][g])
    y = mean(lambda v: changes[v, g][0][f])
    residual = []
    for d in range(3):
        if doors[f][d] == 5:
            a = mean(lambda v: v[f] == d)
            joint = mean(lambda v: v[f] == d and v[g] == e)
            residual.append(joint - a * b + x * y / 9)
    return residual, b


def rival(chart, h, changes, words, steps):
    """Arrange three cancelling transfers and restore both covariances."""
    doors, _, near = chart
    assert near == D
    cells = S["cycles"](h, changes, near)
    delta = Counter(h[6:9])
    delta.subtract(h[61:64])
    for k in range(6, 9):
        assert words[h[k]][:40] == words[h[k + 55]][:40]
        assert words[h[k]] != words[h[k + 55]]
    weights = {}
    for cell in cells:
        cumulative = []
        value = 0
        for v in cell:
            value += delta[v]
            cumulative.append(value)
        assert value == 0
        for v, n in zip(cell, cumulative, strict=True):
            weights[v] = F(1, 144) + F(n - F(sum(cumulative), 48), 1440)
    residual, b = test(doors, U, B, h, changes, weights)
    offsets = [F(0)] * 3
    doors_u = [i for i, v in enumerate(doors[U]) if v == 5]
    for d, r in zip(doors_u, residual, strict=True):
        heavy = next(i for i, c in enumerate(cells) if sum(v[U] == d for v in c) == 19)
        offsets[heavy] = r / b
    remaining = next(
        i
        for i, c in enumerate(cells)
        if all(sum(v[U] == d for v in c) == 18 for d in doors_u)
    )
    offsets[remaining] = -sum(offsets)
    for cell, shift in zip(cells, offsets, strict=True):
        for v in cell:
            weights[v] += shift
            assert weights[v] > 0
    assert sum(weights.values()) == 1 and len(set(weights.values())) > 1
    assert test(doors, U, B, h, changes, weights)[0] == [0, 0]
    for v in h:
        assert weights[steps[v]] - weights[v] == F(delta[steps[v]], 1440)
    for size in (40, 41):
        diff = Counter()
        for v in h:
            diff[words[v][:size]] += weights[v]
            diff[words[steps[v]][:size]] -= weights[v]
        assert (not any(diff.values())) == (size == 40)
    return Counter(weights.values())


def main():
    checked = 0
    for row, chart, far, _ in S["records"]():
        h, changes = S["responses"](row, chart, far)
        n = chart[2]
        f = D - n
        g = B if f == U else W
        d = chart[0][g].index(5)
        steps = {v: changes[v, n][1] for v in h}
        assert set(steps.values()) == set(h)
        words = {}
        for v in h:
            now = v
            entries = []
            for _ in range(41):
                entries.append((now[f], now[g] == d))
                now = steps[now]
            words[v] = tuple(entries)
        assert len(set(words.values())) == 144
        assert len({w[:40] for w in words.values()}) < 144
        if row["sites"] == [3, 0, 5, 12, 27]:
            print(
                "40-report control, weights and multiplicities",
                rival(chart, h, changes, words, steps),
            )
            checked += 1
    assert checked == 2
    print(
        "On 24 charts F's door and G's exit bit identify every start within 41 reports."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
