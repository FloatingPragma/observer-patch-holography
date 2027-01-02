"""Direct rational checks of the process blocks and Choi terms in construct.py."""

from dataclasses import replace
from fractions import Fraction as Q
from itertools import product
from math import gcd, lcm
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).resolve().with_name("construct.py")))
make = C["make"]


def positive(matrix):
    """Schur complements with positive rescaling. A zero pivot needs a zero row."""
    if any(
        a != b
        for row, col in zip(matrix, zip(*matrix, strict=True), strict=True)
        for a, b in zip(row, col, strict=True)
    ):
        return False
    d = lcm(*(a.denominator for row in matrix for a in row))
    t = [[int(a * d) for a in row] for row in matrix]
    n = len(t)
    for i in range(n):
        p = t[i][i]
        if p < 0:
            return False
        if p == 0:
            if any(t[i][i + 1 :]):
                return False
            continue
        rest = range(i + 1, n)
        if not any(t[i][i + 1 :]):
            continue
        # Removing this pivot multiplies the Schur complement by p.
        for j in rest:
            for k in rest:
                t[j][k] = p * t[j][k] - t[j][i] * t[i][k]
        factor = gcd(*(t[j][k] for j in rest for k in rest))
        if factor > 1:
            for j, k in product(rest, repeat=2):
                t[j][k] //= factor
    return True


def instruments(w, side):
    d, out = w.dimensions[2 * side : 2 * side + 2]
    labels = {}
    for x, h in enumerate((w.rows, w.cols)[side]):
        total = [[0] * d for _ in range(d)]
        for a in range(h):
            for label, e in w.choi(side, x, a).items():
                assert label not in labels and label[0] == x
                assert positive(e) and len(e) == d
                for i, j in product(range(d), repeat=2):
                    total[i][j] += e[i][j]
                labels[label] = a, e
        assert all(total[i][j] == int(i == j) for i, j in product(range(d), repeat=2))
    assert len(labels) == out
    return labels


def partial(t, da, db):
    a = tuple(
        sum(t[i * db + k][j * db + k] for k in range(db))
        for i, j in product(range(da), repeat=2)
    )
    b = tuple(
        sum(t[i * db + k][i * db + h] for i in range(da))
        for k, h in product(range(db), repeat=2)
    )
    return a, b


def born(t, e, f):
    d = len(f)
    return sum(
        eij * fkh * t[j * d + h][i * d + k]
        for i, erow in enumerate(e)
        for j, eij in enumerate(erow)
        if eij
        for k, frow in enumerate(f)
        for h, fkh in enumerate(frow)
        if fkh
    )


def check_matrix(w):
    da, na, db, nb = w.dimensions
    first, second = instruments(w, 0), instruments(w, 1)
    tables = {
        (x, y): [[Q(0)] * k for _ in range(h)]
        for x, h in enumerate(w.rows)
        for y, k in enumerate(w.cols)
    }
    a0, b0, ta, tb = {}, {}, {}, {}
    origin = w.block(0, 0, 0, 0)
    count = 0
    for (i, (r, e)), (j, (s, f)) in product(first.items(), second.items()):
        x, a = i
        y, b = j
        t = w.block(x, a, y, b)
        count += 1
        assert len(t) == da * db and positive(t)
        assert sum(t[k][k] for k in range(da * db)) == 1
        left, right = partial(t, da, db)
        assert ta.setdefault(j, left) == left
        assert tb.setdefault(i, right) == right
        if j == (0, 0):
            a0[i] = t
        if i == (0, 0):
            b0[j] = t
        assert all(
            t[k][h] + origin[k][h] == a0[i][k][h] + b0[j][k][h]
            for k, h in product(range(da * db), repeat=2)
        )
        p = born(t, e, f)
        assert p >= 0 and p == w.fine(x, a, y, b)
        tables[x, y][r][s] += p
    assert count == na * nb
    loss = Q(0)
    for (x, y), t in tables.items():
        assert sum(map(sum, t)) == 1
        assert tuple(map(tuple, t)) == w.table(x, y)
        loss += sum(
            p * w.loss[x][y][a][b] for a, row in enumerate(t) for b, p in enumerate(row)
        )
    assert loss == w.loss_value() < w.S
    print(
        "Wire dimensions",
        w.dimensions,
        "blocks",
        count,
        "loss",
        loss,
        "margin",
        w.S - loss,
    )
    return loss


def cyclic(n, k):
    # Every outcome pays on k different remote settings.
    assert 0 < k < n and gcd(n, k) == 1
    return [
        [
            [
                [int((y + x - a) % n < k or (x - y - b) % n < k) for b in range(n)]
                for a in range(n)
            ]
            for y in range(n)
        ]
        for x in range(n)
    ]


def silent():
    # One binary and two silent settings each. Loss is zero off the four arms.
    return [
        [
            [
                [
                    int((x == 0 and y == 1 + a) or (y == 0 and x == 1 + b))
                    for b in range(1 + (y == 0))
                ]
                for a in range(1 + (x == 0))
            ]
            for y in range(3)
        ]
        for x in range(3)
    ]


def bases():
    for q in (2, 4, 8):
        d = q * q
        for x in range(q + 1):
            # Check against all vectors in every basis. Character cancellation
            # makes the overlap depend on the XOR of the two column indices
            # when neither basis is the coordinate basis.
            for y in range(x, q + 1):
                u = C["vector"](q, x, 0)
                for a in range(d):
                    v = C["vector"](q, y, a)
                    assert sum(j * k for j, k in zip(u, v, strict=True)) ** 2 == (
                        (d * d if a == 0 else 0) if x == y else d
                    )


def check():
    bases()
    for loss in [silent(), cyclic(3, 2)]:
        w = make(loss)
        print("Bound", w.S, "uniform", w.uniform, "delta", w.delta, "penalty", w.K)
        check_matrix(w)
        # Make sure omitting the penalty can fail on this example.
        bad = replace(w, K=Q(0))
        assert any(
            not positive(bad.block(x, a, y, b))
            for x, a, y, b in product(range(3), range(4), range(3), range(4))
        )
    large = make(cyclic(5, 2))
    assert large.S == 10 and large.loss_value() < 10
    print("Five settings with five answers each, formula only", large.loss_value())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
