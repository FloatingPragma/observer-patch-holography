"""Rational comparison. Only decimal printing in the report is rounded."""

from fractions import Fraction as Q
import json
from pathlib import Path
from math import isqrt

HERE = Path(__file__).resolve().parent


def dot(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True))


def inverse(matrix):
    n = len(matrix)
    p = [
        [Q(x) for x in line] + [Q(i == j) for j in range(n)]
        for i, line in enumerate(matrix)
    ]
    for i in range(n):
        k = next((k for k in range(i, n) if p[k][i]), None)
        if k is None:
            return None
        p[i], p[k] = p[k], p[i]
        p[i] = [x / p[i][i] for x in p[i]]
        for j in range(n):
            if i != j:
                p[j] = [x - p[j][i] * y for x, y in zip(p[j], p[i], strict=True)]
    out = [row[n:] for row in p]
    for i, row in enumerate(out):
        for j, col in enumerate(zip(*matrix, strict=True)):
            if dot(row, col) != (i == j):
                raise ValueError("Failed exact inverse")
    return out


def norm(m):
    return max(sum(map(abs, line)) for line in m)


def display(a, b):
    return [int(a * 10**8 // 1) / 10**8, int(-(-b * 10**8 // 1)) / 10**8]


def margin(table, delta):
    D = inverse(table)
    if not D:
        return None
    return 1 / (len(table) * norm(D)) - delta


def predict(block, delta):
    a = [r[:-1] for r in block[:-1]]
    col = [r[-1] for r in block[:-1]]
    row = block[-1][:-1]
    m = len(a)
    d = inverse(a)
    if d is None or m * delta * norm(d) >= 1:
        return None
    x = [dot(r, col) for r in d]
    pert = norm(d) * delta * (1 + sum(map(abs, x))) / (1 - m * delta * norm(d))
    center = dot(row, x)
    # r A⁻¹ also predicts how each allowed perturbation of the inputs reaches
    # the held corner. Bounding r and A⁻¹ separately loses this cancellation.
    y = [dot(row, t) for t in zip(*d, strict=True)]
    length = sum(map(abs, x)) + m * pert
    error = delta * length + sum(map(abs, y)) * delta * (1 + length)
    return display(center - error, center + error)


def comparison(block, grid):
    centers = [[Q(a + b, 2 * grid) for a, b in row] for row in block]
    delta = Q(max(b - a for row in block for a, b in row), 2 * grid)
    gap = margin(centers, delta)
    unseen = Q(
        max(
            b - a
            for i, row in enumerate(block)
            for j, (a, b) in enumerate(row)
            if i + 1 < len(block) or j + 1 < len(block)
        ),
        2 * grid,
    )
    prediction = predict(centers, unseen)
    return dict(
        size=len(block),
        half_width=str(delta),
        guaranteed_extra_margin=display(gap, gap)[0]
        if gap is not None and gap > 0
        else None,
        prediction=prediction,
        observed=display(*(Q(x, grid) for x in block[-1][-1])),
    )


def triangle(a, grid, extra=Q(0)):
    # A positive lapse determined up to the two unknown gains.
    def lower(i, j):
        return Q(a[i][j][0], grid) - extra

    def upper(i, j):
        return Q(a[i][j][1], grid) + extra

    def pair(i, j):
        if min(lower(i, j), lower(j, i), lower(i, i), lower(j, j)) <= 0:
            raise ValueError("Inactive pair")
        return (
            lower(i, j) * lower(j, i) / (upper(i, i) * upper(j, j)),
            upper(i, j) * upper(j, i) / (lower(i, i) * lower(j, j)),
        )

    def root(q):
        scale = 10**10
        k = isqrt(q.numerator * scale**2 // q.denominator)
        return Q(k, scale)

    def reading(t):
        return display(root(t[0]), root(t[1]) + Q(1, 10**10))

    ab, bc, ac = pair(1, 2), pair(2, 3), pair(1, 3)
    required = 2 * min(ab[0], bc[0]) - 1
    return dict(
        allowance=str(extra),
        ab=reading(ab),
        bc=reading(bc),
        ac=reading(ac),
        required_ac_lower=display(required, required)[0],
        excluded=required > 0 and required**2 > ac[1],
    )


def transfer(rows):
    grid = rows["grid"]
    table = rows["rows"]
    pairs = [(0, i) for i in range(1, 6)] + [(i, 1 + i % 5) for i in range(1, 6)]
    largest = 0
    rejected = 0
    for report in table:
        s = report["reading"]
        for k, (i, j) in enumerate(pairs):
            lo = 2 * (s[i][0] + s[j][0]) - s[6 + k][1]
            hi = 2 * (s[i][1] + s[j][1]) - s[6 + k][0]
            target = report["opposite"][k]
            if lo > target[1] or hi < target[0]:
                raise ValueError("Opposite reading outside")
            largest = max(largest, hi - lo)
            if hi < target[0] + grid // 1000:
                rejected += 1
    return dict(
        comparisons=len(table) * len(pairs),
        changed_rejected=rejected,
        largest_prediction_width=display(0, Q(largest, grid))[1],
    )


def result():
    raw = json.loads((HERE / "readings.json").read_text())
    a = [v["reading"] for v in raw["rows"]]
    grid = raw["grid"]

    def leading(n, start=0):
        return comparison(
            [row[start : start + n] for row in a[start : start + n]], grid
        )

    return dict(
        reciprocal=[triangle(a, grid, e) for e in (Q(0), Q(1, 25))],
        rest=leading(5, 1),
        ball=leading(6),
        moving=leading(11),
        conformal=leading(16),
        opposite=transfer(raw),
    )


if __name__ == "__main__":
    print(json.dumps(result(), indent=2))
