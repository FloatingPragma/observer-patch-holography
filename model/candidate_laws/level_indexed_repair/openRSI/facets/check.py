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
                q = (w.qa, w.qb)[side]
                size = q * q
                fine = label[1]
                assert 0 <= fine < size and fine % h == a
                vector = C["vector"](q, x, fine)
                for i, j in product(range(d), repeat=2):
                    if max(i, j) < size:
                        assert size * e[i][j] == vector[i] * vector[j]
                    elif i != j:
                        assert e[i][j] == 0
                    else:
                        flag = i - size
                        chosen = (
                            w.chosen[x][flag][0] if side == 0 else w.chosen[flag][x][1]
                        )
                        assert e[i][i] == int(fine == chosen)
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


def parameters(w):
    for x, row in enumerate(w.loss):
        for y, block in enumerate(row):
            chosen = next(
                (i, j)
                for i, line in enumerate(block)
                for j, cost in enumerate(line)
                if cost == 0
            )
            assert chosen == w.chosen[x][y]
    h = len(w.rows) * (w.m - 1) + w.m * len(w.cols) * (w.n - 1)
    assert w.delta == w.S / (2 * w.uniform)
    assert w.K == h + h * h / w.delta
    assert w.normalizer == 1 + w.delta + 2 * w.K


def check_matrix(w):
    parameters(w)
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
        # Test every pair, without assuming the index symmetry of the formula.
        for x in range(q + 1):
            for y in range(x, q + 1):
                for i, j in product(range(d), repeat=2):
                    u = C["vector"](q, x, i)
                    v = C["vector"](q, y, j)
                    assert len(u) == len(v) == d
                    assert sum(a * b for a, b in zip(u, v, strict=True)) ** 2 == (
                        (d * d if i == j else 0) if x == y else d
                    )


def mixed_loss(swap):
    """Guess the remote binary setting, adding two silent settings to one party."""
    rows, cols = (2, 2, 1, 1), (2, 2)
    if swap:
        rows, cols = cols, rows
    return [
        [
            [
                [int(x < 2 and y < 2 and (a != y or b != x)) for b in range(k)]
                for a in range(h)
            ]
            for y, k in enumerate(cols)
        ]
        for x, h in enumerate(rows)
    ]


def mixed(swap):
    """Inspect actual asymmetric blocks, including both flag sectors and R_i."""
    w = make(mixed_loss(swap))
    parameters(w)
    m, n = w.m, w.n
    assert (m, n) == ((4, 16) if swap else (16, 4))
    assert w.dimensions == ((8, 8, 18, 64) if swap else (18, 64, 8, 8))
    assert w.S == 2 and w.uniform == 3
    da, _, db, _ = w.dimensions
    first, second = instruments(w, 0), instruments(w, 1)
    # Two active settings, two silent ones, both chosen and duplicate labels.
    samples = (
        (0, 0, 0, 0),
        (0, 1, 1, 0),
        (1, 0, 0, 1),
        (1, 15, 1, 2),
        (2, 14, 1, 3),
        (3, 5, 0, 2),
    )
    for x, a, y, b in samples:
        if swap:
            x, a, y, b = y, b, x, a
        _, e = first[x, a]
        _, f = second[y, b]
        t = w.block(x, a, y, b)
        assert len(t) == da * db and positive(t)
        assert sum(t[u][u] for u in range(da * db)) == 1
        assert born(t, e, f) == w.fine(x, a, y, b)
        # Compare every entry to the sector equations. Build the centered
        # terms independently, directly from the instruments' Q submatrices.
        left = [first[s, w.chosen[s][y][0]][1] for s in range(len(w.rows))]
        right = [second[r, v][1] for r, (u, v) in enumerate(w.chosen[x]) if u == a]

        def centered(projectors, dim):
            return [
                [
                    dim * sum(p[i][j] for p in projectors)
                    - len(projectors) * int(i == j)
                    for j in range(dim)
                ]
                for i in range(dim)
            ]

        t0 = centered(left, m)
        r0 = centered(right, n)
        for u, v in product(range(da * db), repeat=2):
            i, k = divmod(u, db)
            j, o = divmod(v, db)
            value = t[u][v]
            if max(i, j) < m and max(k, o) < n:
                expected = (1 + w.delta) * int(u == v)
                if k == o:
                    expected += t0[i][j] + w.K * (int(i == j) - e[i][j])
                if i == j:
                    expected += m * r0[k][o] + w.K * (int(k == o) - f[k][o])
                assert m * n * w.normalizer * value == expected
            elif max(i, j) < m and k == o == n + x:
                assert m * w.normalizer * value == w.K * e[i][j]
            elif max(k, o) < n and i == j == m + y:
                assert n * w.normalizer * value == w.K * f[k][o]
            else:
                assert value == 0
    print(
        "Mixed fine counts",
        m,
        n,
        "selected blocks",
        len(samples),
        "of",
        w.dimensions[1] * w.dimensions[3],
    )


def check():
    bases()
    mixed(False)
    mixed(True)
    for loss in [silent(), cyclic(3, 2)]:
        w = make(loss)
        print("Bound", w.S, "uniform", w.uniform, "delta", w.delta, "penalty", w.K)
        loss_value = check_matrix(w)
        if w.rows[0] == 2:
            # Exchange Alice's answer labels to recover the proposal's score.
            score = (
                w.table(0, 1)[1][0]
                - w.table(0, 2)[1][0]
                - w.table(1, 0)[0][0]
                + w.table(2, 0)[0][0]
            )
            assert score == 2 - loss_value == 1 + Q(3, 65165)
        else:
            assert w.S - loss_value == Q(42, 87131)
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
