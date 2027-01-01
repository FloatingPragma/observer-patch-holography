"""Exact classification of clock and detector readings on the three-block drive."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DATA = run_path(str(HERE / "replay.py"))
TEST = DATA["TEST"]
power = TEST["power"]
ab = TEST["S"]["charge"]
STATES = TEST["STATES"]
SITES = TEST["SITES"]
HUB = run_path(str(HERE / "same_clock/replay.py"))
h = HUB["h"]
read = HUB["reading"]


def root_sum(exponents):
    return tuple(map(sum, zip(*(power(x) for x in exponents), strict=True)))


def verify_modes():
    # Test all real eigenvalues and all powers that could become real.
    increments = list(TEST["S"]["GENERATORS"].values())
    real = {}
    for r, s in product(range(18), range(3)):
        powers = [
            r * (a + 2 * c) + 6 * s * (b + 2 * d)
            for (a, b), (c, d) in product(increments, repeat=2)
        ]
        value = root_sum(powers)
        if r % 3:
            assert all(value != root_sum(k - x for x in powers) for k in range(18))
        else:
            expected = 1 if s else 7 if r % 9 else 16
            assert value == (expected * (-1) ** r, 0, 0, 0, 0, 0)
            real[r, s] = value[0]
    assert Counter(real.values()) == {16: 1, 7: 2, 1: 6, -1: 6, -7: 2, -16: 1}
    assert {h(x) for x in STATES if ab(x)[0] % 6 == ab(x)[1] == 0} == {0, 2, 4}
    return real


def transfer(records):
    rows = {}
    for x, d, e, y, _, _ in records:
        assert (d, e) not in rows.setdefault(x, {})
        rows[x][d, e] = y
    assert all(set(r) == set(product(SITES, repeat=2)) for r in rows.values())
    for x, words in rows.items():
        got = Counter(read(y) for y in words.values())
        for t in product(range(3), repeat=2):
            assert got[t] == 1 + 2 * int(t[0] == read(x)[0]) + int(t == read(x))
    return rows


def census():
    steps = DATA["panel"]()["5/1"]
    rows = transfer(steps)
    assert set(rows) == STATES
    assert Counter(step[-2] for step in steps) == {
        9: 102,
        10: 369,
        11: 264,
        12: 117,
        13: 12,
    }
    for x, d, e, y, receipts, _ in steps:
        assert 2 * receipts + h(x) - h(y) == 21
        assert 2 * receipts != 21 and 2 * receipts + h(y) - h(x) != 21
        assert (h(x) - h(y)) % 2 == 1
    # Check connectivity for uniqueness of the additive correction.
    reached = {steps[0][0]}
    for x, _, _, y, _, _ in steps:
        assert x in reached
        reached.add(y)
    assert reached == STATES and steps[0][0] == steps[-1][3]
    # Native equal-first-count control, all 54 starts and four second choices.
    for e in SITES:
        w = {x: rows[x]["W", e] for x in STATES}
        p = {x: rows[x]["P", e] for x in STATES}
        assert set(w.values()) == set(p.values()) == STATES
        shift = {w[x]: p[x] for x in STATES}
        inverse = {v: k for k, v in shift.items()}
        for x, y in shift.items():
            a, b = ab(x)
            assert ab(y) == (a, (b + 1) % 3)
            assert shift[y] == inverse[x] and shift[shift[y]] == x
    return len(steps), len(rows) * len(SITES)


def reweight(steps, weights):
    """Exact counterfactual donor weights on the same measured questions."""
    table = dict(zip(SITES, weights, strict=True))

    def moment(axis):
        total = norm = 0
        for s, d, e, t, _, _ in steps:
            weight = table[d] * table[e]
            x = 3 * int(read(s)[axis] == 0) - 1
            y = 3 * int(read(t)[axis] == 0) - 1
            total += weight * x * y
            norm += weight * x * x
        return F(total, norm)

    return moment(0), moment(1)


def adjusted():
    steps = HUB["panel"]()["5/1"]
    rows = transfer(steps)
    assert set(rows) == HUB["CUTS"]
    assert all(t == 14 for *_, t, _ in steps)
    for n in range(7):
        p = F(n, n + 3)
        assert reweight(steps, (n, 1, 1, 1)) == (1 - 3 * p + 3 * p * p, p * p)
    assert reweight(steps, (0, 1, 1, 2)) == (1, F(1, 16))
    return len(steps)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Real modes times 16", verify_modes())
    print("Combined intervals and paired controls", census())
    print("Conditioned 14-receipt comparisons", adjusted())
