"""Identify spatial dispersion from disjoint observer records, without a fitted clock rate."""

from fractions import Fraction as Q
import json
from pathlib import Path

from flint import fmpz_mat


def infer(first):
    """Solve a twenty-column integer Hankel system before undoing the raw gain."""
    if len(first) != 40:
        raise ValueError("Forty values required")
    h = fmpz_mat([first[k : k + 20] for k in range(20)])
    if h.rank() != 20:
        raise ValueError("Underdetermined phase transfer")
    rhs = fmpz_mat([[-v] for v in first[20:]])
    column = h.solve(rhs)
    return tuple(
        Q(int(v.numerator), int(v.denominator) * 6 ** (20 - j))
        for j, (v,) in enumerate(column.tolist())
    ) + (Q(1),)


def interpolate(left, right, s):
    return tuple(a + Q(s + 2, 2) * (b - a) for a, b in zip(left, right, strict=True))


def extrapolate(series, relation, length):
    n = len(relation) - 1
    if len(series) < n or relation[-1] != 1:
        raise ValueError("Incomplete initial data or nonmonic relation")
    x = list(series)
    weights = [v * 6 ** (n - j) for j, v in enumerate(relation[:-1])]
    while len(x) < length:
        x.append(-sum(a * b for a, b in zip(x[-n:], weights, strict=True)))
    return x


def score(data):
    first, second, zero, high, blank = data["books"]
    a, b = infer(first[:40]), infer(second[:40])
    p = interpolate(a, b, -3)
    if p != p[::-1] or sum(p):
        raise ValueError("No reciprocal root through zero")
    # lambda**(-10)*P(lambda,s) as a polynomial of cos(omega) at 1.
    slope = sum(y - x for x, y in zip(a, b, strict=True)) / 2
    derivative = 2 * sum(j * j * v for j, v in enumerate(p[10:]))
    v2 = 12 * slope / derivative

    def matches(book, rule, start):
        y = extrapolate(book[:start], rule, len(book))
        return sum(x == v for x, v in zip(y[start:], book[start:], strict=True))

    out = [
        matches(book, interpolate(a, b, s), start)
        for book, s, start in zip(
            (first, second, zero, high), (-2, 0, -3, 6), (40, 40, 20, 20), strict=True
        )
    ]
    wrong = [
        matches(zero, interpolate(a, b, 6), 20),
        matches(high, p, 20),
        matches(blank, p, 20),
    ]
    rank = fmpz_mat([zero[j : j + 20] for j in range(20)]).rank()
    return dict(
        seed=data["seed"],
        right=out,
        wrong=wrong,
        rank=rank,
        speed_squared=str(v2),
        left=list(map(str, a)),
        right_polynomial=list(map(str, b)),
    )


if __name__ == "__main__":
    for seed in (14130239, 14130240):
        trial = json.loads(Path(__file__).with_name(f"disk_{seed}.json").read_text())
        print(json.dumps(score(trial)))
