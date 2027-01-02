"""Two preparations at 10. Exact book checks and finite controls for the cost proof."""

from collections import Counter
from fractions import Fraction
from math import cos, dist, isclose, pi, sin, sqrt
from pathlib import Path
from runpy import run_path

L = run_path(str(Path(__file__).with_name("last_unit.py")))
T, E = L["T"], L["E"]


def pairs():
    panel = T["load"](T["EX"] / "two_readings.json.gz", T["PANEL"])
    drives = T["load"](E["SKY"] / "drives.json.gz", T["DRIVES"])
    counts = Counter()
    for r, q in zip(panel, drives, strict=True):
        if r[2] != r[3]:
            continue
        counts[r[0]] += 1
        low, high = (T["decode"](r, q[j]) for j in (2, 3))
        assert low[10][:178] == high[10][:178]
        stock = Counter()
        for units, w in ((102, low), (103, high)):
            L["check_words"](w, units)
            balance = [1 + units]
            for v in w[10]:
                balance.append(balance[-1] + (1 if v > 0 else -1))
            windows = []
            total = sum(v > 0 for v in w[40])
            assert total == units - 81
            for i in range(1, total - 2, 3):
                windows.append(E["window"](w, (40, 23, 10), i, i + 3))
            assert all(b < c for (_, b), (c, _) in zip(windows, windows[1:]))
            assert len(windows) == units - 96
            if units == 102:
                assert E["window"](w, (40, 23, 10), 19, 21) == (169, 174)
            for j, k in enumerate(L["ENDS"]):
                x = (92, 77, 62, 49, 38, 34, 21, 6)[j] - (103 - units)
                assert w[10][k - 6 : k] == (-3, -23, -42) * 2
                assert (balance[k - 3], balance[k]) == (x, x - 3)
                stock.update([x, x - 3])
                in_window = [
                    h for h, (a, b) in enumerate(windows) if a <= k - 3 and k <= b
                ]
                expected = (0, 1, 2, 3, 4, 4, 5, 6)[j]
                assert in_window == ([expected] if expected < len(windows) else [])
        assert len(stock) == 31 and stock.most_common(1) == [(34, 2)]
    assert counts == {0: 72, 1: 72}
    print("Pairs by priority", sorted(counts.values()), "31 distinct balances")


def arc(states, x, y, n):
    """Apply the same sequence of rank-one reflections to every input."""
    costs = [0.0] * len(states)
    for j in range(n):
        t = (j + 0.5) * pi / (2 * n)
        v = [sin(t) * a - cos(t) * b for a, b in zip(x, y, strict=True)]
        for k, state in enumerate(states):
            overlap = sum(a.conjugate() * b for a, b in zip(v, state, strict=True))
            costs[k] += pi * abs(overlap) ** 2
            states[k] = [b - 2 * overlap * a for a, b in zip(v, state, strict=True)]
    return costs


def check():
    pairs()
    e, h, f = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    a = (sqrt(0.5), -sqrt(0.5), 0)
    for n in (1, 2, 8, 64, 512):
        for phase in (-1, 1j):
            states = [e, h, f]
            out = tuple(phase * t for t in a)
            cost1 = arc(states, a, f, n)
            cost2 = arc(states, f, out, n)
            for i, inp in enumerate((e, h)):
                target = [
                    z + (phase - 1) * a[i] * t for z, t in zip(inp, a, strict=True)
                ]
                assert (
                    max(abs(x - y) for x, y in zip(states[i], target, strict=True))
                    < 1e-11
                )
                price = cost1[i] + cost2[i]
                assert isclose(price, n * pi * sin(pi / (4 * n)) ** 2, rel_tol=1e-10)
                assert price <= pi**3 / (16 * n)
            assert dist([abs(x) for x in states[2]], f) < 1e-11
        # Two disjoint planes for the four distinct stock answers.
        basis = [tuple(int(i == k) for i in range(4)) for k in range(4)]
        states = basis[:2]
        for j in (0, 1):
            costs = arc(states, basis[j], basis[j + 2], n)
            assert costs[1 - j] == 0
            assert isclose(costs[j], price, rel_tol=1e-10)
            assert dist(states[j], basis[j + 2]) < 1e-11
    assert price < 0.004
    for delta in (0.001, 0.1, 0.5):
        assert cos(2 * delta) + 2 * delta < pi / 2
    trips = 6
    assert 8 * trips == 48
    ratio = Fraction(1, 3 * trips)
    release = Fraction(2, 3) / (ratio**2 * (1 - 2 * trips * ratio))
    assert release == 648 and release * 7 / 2 == 2268
    print("At n=512 swap cost per input in hbar units", round(price, 6))
    print("Conditional joint coefficient at c=1", round(2268 * pi, 3))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
