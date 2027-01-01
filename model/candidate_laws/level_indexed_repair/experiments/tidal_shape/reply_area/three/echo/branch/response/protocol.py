"""Recover a passive response from local replies. No branch map or turn survey input."""

from fractions import Fraction as F
from itertools import combinations
from math import lcm

LIMIT = 27


def readings(grants, issue, receipt):
    """List one bit per dispatch down the chosen door. One unit per grant."""
    answer = []
    cost = []
    for index, book in enumerate(grants, 1):
        assert len(book) % 2 == 1
        assert all((b < 3) == (j % 2 == 0) for j, b in enumerate(book))
        for j, v in enumerate(book):
            if v == issue:
                returned = j + 1 < len(book)
                if returned and receipt is not None:
                    assert book[j + 1] == receipt
                answer.append(int(returned))
                cost.append(index)
    return answer, cost


def at_y(bits, cost):
    positive = [j for j, b in enumerate(bits) if b]
    # Ignore the first three complete turns, including any initial transient at 9.
    sums = [3 - (b - a) for a, b in zip(positive, positive[1:])]
    assert all(s in (0, 1, 2) for s in sums)
    return sums[3:], [cost[j] for j in positive[4:]]


def possible(prefix, indirect):
    if not indirect:
        yield prefix, ()
        return
    for ones in combinations(range(7), 3):
        word = tuple(v - int(j % 7 in ones) for j, v in enumerate(prefix))
        if set(word) <= {0, 1}:
            yield word, ones


def candidates(prefix, indirect):
    # A tail of length start followed by a cycle of length period. Retain
    # every explanation. A repeated substring by itself proves no period.
    for word, ones in possible(prefix, indirect):
        for start in range(LIMIT):
            for period in range(1, LIMIT + 1 - start):
                if word[start + period :] == word[start:-period]:
                    yield (
                        F(sum(word[start : start + period]), period),
                        word[start : start + period],
                        start,
                        ones,
                    )


def infer(series, cost, indirect):
    """Stop at the first certified mean. Hold back the rest of the book."""
    assert len(series) >= LIMIT
    for n in range(LIMIT, len(series) + 1):
        fits = list(candidates(series[:n], indirect))
        means = {f[0] for f in fits}
        assert means
        if len(means) == 1:
            (mean,) = means
            break
    else:
        raise AssertionError("Unresolved branch response")
    return mean, n, cost[n - 1], fits


def withheld(series, n, fits):
    # Report how many later symbols have a unique prediction already at the cut.
    fixed = 0
    for j in range(n, len(series)):
        votes = {
            cycle[(j - start) % len(cycle)] + int(j % 7 in ones)
            for _, cycle, start, ones in fits
        }
        assert series[j] in votes
        fixed += int(len(votes) == 1)
    assert fixed == len(series) - n and fixed > 0
    return fixed


def predict(t):
    # Eliminate the fixed off-route branches. The leaf at S touches P.
    leaf = F(1, 3)
    pair = 1 / (3 - 2 * leaf)  # 5 with leaves 12,14 or 9 with leaves 20,2
    stem = 1 / (3 - leaf)  # 16 with leaf 33
    off_y = 1 / (3 - pair - t)  # 18
    diag = (3 - leaf, F(3), 3 - pair, 3 - stem - off_y)
    matrix = [
        [diag[i] if i == j else F(-int(abs(i - j) == 1)) for j in range(4)]
        + [F(i == j) for j in range(4)]
        for i in range(4)
    ]
    for i, row in enumerate(matrix):
        matrix[i] = [v / row[i] for v in row]
        for j in range(4):
            if i != j:
                matrix[j] = [
                    v - matrix[j][i] * x
                    for v, x in zip(matrix[j], matrix[i], strict=True)
                ]
    response = [r[4:] for r in matrix]
    dose = lcm(*(q.denominator for r in response for q in r))
    return dose, [[int(v * dose) for v in r] for r in response]
