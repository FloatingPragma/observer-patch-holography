"""Deterministic, fair and unrestricted two-appointment exchange bits."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
import json
from math import gcd
from pathlib import Path

from flint import fmpq_mat, fmpz_mat
import numpy as np

from . import crossing_bit as c
from ..row_23 import neutral_balance as n

OUT = Path(__file__).with_suffix(".json")
ORDER = (1, 3, 0, 2, 4)  # 23 45 12 34 56 in both time orders


def panel(start="B", ask=ORDER):
    """Earlier signs are sharp. Missing signs are not measured."""
    earlier, later, pre, step = (
        (ORDER[:2], ORDER[2:], n.ID, n.B)
        if start == "B"
        else (ORDER[2:], ORDER[:2], n.B, n.A)
    )
    rows = []
    for bits in product(range(2), repeat=len(ask)):
        word = dict(zip(ask, bits, strict=True))

        def projection(links):
            x = n.ID
            for i in links:
                if i in word:
                    x = x @ (n.P[i] if word[i] else n.ID - n.P[i])
            return x

        u = projection(later) @ step @ projection(earlier) @ pre
        rows.append(u.conj().T @ u)
    assert np.array_equal(sum(rows), n.ID)
    return np.array(rows)


def retain(rows, keep):
    out = np.zeros((2 ** len(keep), 20, 20), complex)
    for bits, e in zip(product(range(2), repeat=5), rows, strict=True):
        out[sum(bits[ORDER.index(i)] << j for j, i in enumerate(reversed(keep)))] += e
    return out


def columns(rows):
    return [
        [int(x) for x in r]
        for r in (n.flat([n.Q, *rows], 2**14) * c.matched()).tolist()
    ]


def coordinates(table):
    q = table[0]
    i = next(j for j, k in enumerate(q) if k)
    raw = [
        [q[i] * x[j] - q[j] * x[i] for j in range(4) if j != i]
        + [x[i] * (1 if q[i] > 0 else -1)]
        for x in table
    ]
    units = [max(1, gcd(*col)) for col in zip(*raw)]
    return [tuple(x // y for x, y in zip(row, units)) for row in raw]


def halves(groups, den):
    """Repeated rows need only their total number of yes tickets."""
    parts = [[], []]
    cost = [1, 1]
    for row, indices in sorted(groups.items(), key=lambda e: -len(e[1])):
        j = int(cost[0] > cost[1])
        m = len(indices) * den
        parts[j].append((row, m))
        cost[j] *= m + 1
    return parts


def sums(groups):
    tab = {(0, 0, 0): (0, ())}
    for (a, b, c0, g), limit in groups:
        new = {}
        for (x, y, z), (value, record) in tab.items():
            for i in range(limit + 1):
                key = (x + i * a, y + i * b, z + i * c0)
                v = (value + i * g, (*record, i))
                if key not in new or v > new[key]:
                    new[key] = v
        tab = new
    return tab


def best(rows, den):
    q, *weights = coordinates(columns(rows))
    groups = defaultdict(list)
    for k, row in enumerate(weights):
        groups[row].append(k)
    left, right = halves(groups, den)
    a, b = sums(left), sums(right)
    score, tickets = max(
        (v + b[(-x, -y, -z)][0], r + b[(-x, -y, -z)][1])
        for (x, y, z), (v, r) in a.items()
        if (-x, -y, -z) in b
    )
    result = [0] * len(rows)
    for (row, _), amount in zip(left + right, tickets, strict=True):
        for index in groups[row]:
            result[index] = min(amount, den)
            amount -= result[index]
    return Fraction(score, q[3] * den), result


# Certificate indices only. Compute the exact probabilities and prove optimality below.
CERT = {
    "B": (
        (3, 5, 8),
        (6, 7, 9, 10, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, *range(23, 32)),
    ),
    "A": (
        (9, 16, 29),
        (2, 3, 6, 7, 10, 11, 14, 15, 18, 19, 20, 22, 23, 24, 26, 27, 30),
    ),
    "either": (
        (9, 13, 16, 17, 22, 25),
        (2, 3, 6, 7, 10, 14, 15, 18, 19, 20, 21, 23, 24, 26, 27, 28, 29, 30, 31),
    ),
}


def optimum(key, tables):
    """Simultaneous primal construction and dual supporting linear functional."""
    cuts = "BA" if key == "either" else key
    matrix = [sum(rows, []) for rows in zip(*(tables[k] for k in cuts), strict=True)]
    q, *rows = matrix
    pivots, ones = CERT[key]
    size = len(pivots) + 1
    for idx in combinations(range(len(q)), size):
        m = fmpq_mat(
            [[matrix[i][j] for j in idx] for i in (0, *[1 + p for p in pivots])]
        )
        if m.det():
            break
    u = m.solve(fmpq_mat([[1]] + [[0]] * (size - 1)))
    dual = fmpq_mat([[r[j] for j in idx] for r in rows]) * u
    upper = sum(max(x, 0) for x in dual.entries())
    sol = m.transpose().solve(fmpq_mat([[sum(rows[i][j] for i in ones)] for j in idx]))
    gain = sol[0, 0]
    probs = [int(i in ones) for i in range(32)]
    for k, i in enumerate(pivots):
        probs[i] = -sol[k + 1, 0]
    assert min(probs) >= 0 and max(probs) <= 1 and upper == gain
    assert all(
        sum(x * a for x, a in zip(probs, col)) == gain * g
        for g, col in zip(q, zip(*rows))
    )
    return dict(gain=str(gain), yes=[str(p) for p in probs])


def switching(panels):
    """A phase varying independently across arms must preserve the intercept."""
    delta = panels["B"] - panels["A"]
    steady = n.steady_basis()[0]
    nuisance = n.flat([0 * n.ID, *delta], 2**14) * steady.transpose()
    rows = [a + b for a, b in zip(columns(panels["B"]), nuisance.tolist(), strict=True)]
    return [fmpz_mat(v).rank() for v in (rows[1:], rows)]


def report():
    panels = {key: panel(key) for key in "BA"}
    tables = {key: columns(x) for key, x in panels.items()}
    fair, yes = best(panels["B"], 2)
    by_size = []
    for size in range(1, 5):
        by_size.append(
            str(
                max(
                    best(retain(panels["B"], keep), 2)[0]
                    for keep in combinations(ORDER, size)
                )
            )
        )
    probes = {}
    for start in "BA":
        first, last = (ORDER[:2], ORDER[2:]) if start == "B" else (ORDER[2:], ORDER[:2])
        for size in range(len(first) + 1):
            for subset in combinations(first, size):
                rows = panel(start, subset + last)
                assert not best(rows, 1)[0]
                if start == "B" and len(subset) < 2:
                    assert not best(rows, 2)[0]
        probes[start] = optimum(start, tables)
    probes["either"] = optimum("either", tables)
    return dict(
        manifest=json.loads(c.INPUTS.read_text())["manifest"],
        word=["23", "45", "12", "34", "56"],
        deterministic="0",
        fair_B=dict(gain=str(fair), tickets=yes),
        best_fair_B_by_retained=by_size + [str(fair)],
        switching_rank=switching(panels),
        randomized=probes,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
