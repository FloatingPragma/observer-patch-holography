"""Exact lower and upper certificates for a passive detector at 23."""
from fractions import Fraction as Q
from itertools import accumulate, combinations
from math import prod
from pathlib import Path
from runpy import run_path

SOURCE = run_path(str(Path(__file__).with_name("records.py")))
R = SOURCE["R"]
KINDS = (-40, -10, -38, 10, 38, 40)


def lags(steps, answers, word_price):
    """Integer encoding of multiset differences. No numerical timing fit."""
    # The base exceeds twice every possible coefficient. Equality of
    # differences therefore implies equality of every signed multiplicity.
    units = [(s,) for s in steps] if word_price else steps
    kinds = dict.fromkeys(k for row in units for k in row)
    base = 1 + 2 * sum(map(len, units))
    price = {k: base**j for j, k in enumerate(kinds)}
    dates = list(accumulate(sum(price[k] for k in row) for row in units))
    zeros = {t - u for t, a in zip(dates, answers, strict=True)
             for u, b in zip(dates, answers, strict=True) if a != b}

    def gap(i, j):
        return dates[i - 1] - dates[j - 1]

    return gap, zeros


def ordinary(record, r):
    # The five named positions in each block. There is no final g.
    m = 6 * r
    sizes, steps = record.sizes[:m], record.steps[:m]
    assert sizes == "112111" + "222111" * (r - 1)
    c, a, b, d, e = (steps[i] for i in (1, 2, 3, 5, 7))
    assert steps[1:] == ((c,) + (a, b, c, d, a, e) * r)[:m - 1]
    assert sorted(a + e) == sorted(c + d)
    u, v, w, z, g = (list(range(i, m + 1, 6)) for i in (2, 3, 4, 6, 7))
    gap, zeros = lags(steps, sizes, True)
    assert all(gap(i, j) in zeros for i, j in combinations(v + g + w, 2))

    gap, zeros = lags(steps, sizes, False)
    chosen = v + g + w + z[:-1] + u[:2]
    assert len(set(chosen)) == 4 * r
    pair = [(w[-1], u[0]), (u[1], g[0])]
    missed = {frozenset((i, j)) for i, j in combinations(chosen, 2) if gap(i, j) not in zeros}
    assert missed <= {frozenset(p) for p in pair}
    assert sum(gap(*p) for p in pair) == gap(z[-1], v[0]) in zeros

    # Independent interval prices. The initial ray is slot zero.
    turns = 3 * r - 1
    price = {a: r, b: r, c: turns, d: turns, e: turns}
    slots = accumulate((price[t] for t in steps[1:]), initial=0)
    assert "".join("2" if 1 <= k % turns < 2 * r else "1" for k in slots) == sizes


def first_six(record):
    assert record.sizes[:6] == "112131"
    gap, zeros = lags(record.steps[:7], record.sizes[:7], False)
    assert all(gap(i, j) in zeros for i, j in combinations(range(2, 7), 2))


def prices(r):
    """One positive integer assignment for three separate spectral experiments."""
    moduli = (4 * r - 1, 5, 2)
    product = prod(moduli)
    targets = (
        (1, 1, r + 1, 4 * r - 2, 4 * r - 2, 3 * r - 2),
        (2, 1, 1, 5, 1, 4),
        (1, 2, 2, 2, 2, 2),
    )
    cost = {}
    for kind, residues in zip(KINDS, zip(*targets, strict=True), strict=True):
        total = 0
        for rem, m in zip(residues, moduli, strict=True):
            step = product // m
            total += rem * step * pow(step, -1, m)
        cost[kind] = total % product or product
    return moduli, cost


def realize(trials, p, q):
    """Simultaneously attain the three bounds and preserve the direct payment order."""
    moduli, cost = prices(R)
    count = 6 * R
    # Add a whole number of spectral periods on every return from 40.
    # All unboosted signed costs in the sample sum to less than one unit.
    unit = prod(moduli) * (1 + max(sum(map(len, t.steps[:count])) for t in trials))
    cost[40] += 6 * (p + q) * unit
    start = (p - q - 6 * (p + q)) * unit
    for h, (trial, modulus) in enumerate(zip(trials, moduli, strict=True)):
        dates = list(accumulate(sum(cost[x] for x in s) for s in trial.steps[:count]))
        slots = [(v - dates[0]) % modulus for v in dates]
        if h == 0:
            answers = ["2" if 1 <= k < 2 * R else "1" for k in slots]
        elif h == 1:
            answers = ["12311"[k] for k in slots]
        else:
            answers = ["12"[k] for k in slots]
        assert "".join(answers) == trial.sizes[:count]
        previous = start
        last = 0
        for i, (t, word) in enumerate(zip(dates, trial.steps[:count], strict=True)):
            # Relative to the first receipt. Here only the first raw
            # 19 mark of each triple rises, by two at the first increase.
            receipt = 2 * unit * (p * i + q * max(0, 3 * (i // 3) - 1))
            end = start + t - dates[0]
            assert end < receipt
            if i:
                assert word.count(40) == int(i % 3 == 1)
                if 40 in word:
                    # Even the posting that receives the reply fits strictly.
                    assert previous + sum(cost[k] for k in word[:word.index(40) + 1]) > last
            previous, last = end, receipt


def tolerance(r):
    # Use pi < 22/7. The test only uses rational arithmetic.
    delta = (Q(2, 10000) + Q(1, 10000)) / Q(9999, 10000) + Q(44, 7 * 12000)
    k = 4 * r - 3
    assert (1 + delta) / 2 < Q(71, 100)**2
    assert Q(29, 100) * (1 - (k - 1) * delta) > 2 * k * delta**2


def check():
    for key, _, *rows in SOURCE["A"]["read"]():
        for grants, words, _ in rows:
            if grants[-1] == 0:
                record, _ = SOURCE["measured"](words, key[0])
                ordinary(record, grants[1] // 20)
    for trials in SOURCE["check"]():
        ordinary(trials[0], R)
        first_six(trials[1])
        assert trials[2].sizes[:2] == "12"
        for p, q in ((20, 19), (79, 77)):
            realize(trials, p, q)
    tolerance(R)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    print("Both priorities. The three sharp minima are 1027, 5 and 2.")
