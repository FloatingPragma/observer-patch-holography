"""Exact process and instruments for PC-091397. See README.md for the proof."""

from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cache
from itertools import product


def order(count, answers):
    q = 2
    while count > q + 1 or answers > q * q:
        q *= 2
    return q


def remainder(f, g):
    """Polynomials over the two-element field, low coefficients first."""
    while f.bit_length() >= g.bit_length():
        f ^= g << (f.bit_length() - g.bit_length())
    return f


@cache
def modulus(q):
    degree = q.bit_length() - 1
    assert 1 << degree == q and degree > 0
    for f in range(q + 1, 2 * q, 2):
        if all(remainder(f, g) for g in range(2, 1 << (degree // 2 + 1))):
            return f
    raise AssertionError("Missing irreducible polynomial")


def field_product(q, x, u):
    out = 0
    while x:
        if x & 1:
            out ^= u
        u <<= 1
        x >>= 1
    return remainder(out, modulus(q))


@cache
def vector(q, x, a):
    """m=q² entries, norm q. Setting zero uses the coordinate basis."""
    assert 0 <= x <= q and 0 <= a < q * q
    if x == 0:
        return tuple(q * int(j == a) for j in range(q * q))
    return tuple(
        (-1)
        ** (
            (
                (field_product(q, x - 1, u) & v).bit_count()
                + (a & (u * q + v)).bit_count()
            )
            % 2
        )
        for u, v in product(range(q), repeat=2)
    )


@cache
def projector(q, x, a):
    v = vector(q, x, a)
    return tuple(tuple(Q(j * k, q * q) for k in v) for j in v)


def matrix(dim, entry):
    return tuple(tuple(Q(entry(i, j)) for j in range(dim)) for i in range(dim))


@dataclass(frozen=True)
class Witness:
    loss: tuple
    rows: tuple
    cols: tuple
    qa: int
    qb: int
    chosen: tuple
    S: Q
    uniform: Q
    delta: Q
    K: Q

    @property
    def m(self):
        return self.qa**2

    @property
    def n(self):
        return self.qb**2

    @property
    def normalizer(self):
        return 1 + self.delta + 2 * self.K

    @property
    def dimensions(self):
        x, y = len(self.rows), len(self.cols)
        return self.m + y, x * self.m, self.n + x, y * self.n

    def fine(self, x, a, y, b):
        """Closed form after trace contraction, before grouping copies."""
        u, v = self.chosen[x][y]
        return (
            self.delta / (self.m * self.n)
            + int((a, b) == (u, v))
            + self.K * (Q(int(b == v), self.m) + Q(int(a == u), self.n))
        ) / self.normalizer

    def table(self, x, y):
        """Normalized table of reported answers, using the original alphabet."""
        h, k = self.rows[x], self.cols[y]
        aa = [(self.m + h - 1 - a) // h for a in range(h)]
        bb = [(self.n + k - 1 - b) // k for b in range(k)]
        u, v = self.chosen[x][y]
        return tuple(
            tuple(
                (
                    self.delta * Q(aa[a] * bb[b], self.m * self.n)
                    + int((a, b) == (u, v))
                    + self.K
                    * (Q(aa[a] * int(b == v), self.m) + Q(bb[b] * int(a == u), self.n))
                )
                / self.normalizer
                for b in range(k)
            )
            for a in range(h)
        )

    def loss_value(self):
        return (self.delta * self.uniform + 2 * self.K * self.S) / self.normalizer

    def effect(self, side, x, a):
        """Input part of a fine Choi term. Its output index is (x,a)."""
        assert side in (0, 1)
        q = (self.qa, self.qb)[side]
        dim = self.dimensions[2 * side]
        p = projector(q, x, a)

        def entry(i, j):
            if i < q * q and j < q * q:
                return p[i][j]
            if i != j:
                return 0
            t = i - q * q
            return int(
                a == (self.chosen[x][t][0] if side == 0 else self.chosen[t][x][1])
            )

        return matrix(dim, entry)

    def choi(self, side, x, answer):
        """Nonzero diagonal output positions and their input matrices."""
        length = (self.rows, self.cols)[side][x]
        assert 0 <= answer < length
        return {
            (x, a): self.effect(side, x, a)
            for a in range(answer, (self.m, self.n)[side], length)
        }

    def block(self, x, a, y, b):
        """W at one diagonal pair of output indices, input order A then B."""
        da, _, db, _ = self.dimensions
        m, n = self.m, self.n
        e, f = projector(self.qa, x, a), projector(self.qb, y, b)
        first = [
            projector(self.qa, u, self.chosen[u][y][0]) for u in range(len(self.rows))
        ]
        second = [
            projector(self.qb, v, t)
            for v, (s, t) in enumerate(self.chosen[x])
            if s == a
        ]
        left = matrix(
            m,
            lambda i, j: sum(m * p[i][j] - int(i == j) for p in first)
            + self.K * (int(i == j) - e[i][j]),
        )
        right = matrix(
            n,
            lambda k, other: sum(
                m * (n * p[k][other] - int(k == other)) for p in second
            )
            + self.K * (int(k == other) - f[k][other]),
        )

        def entry(u, v):
            i, k = divmod(u, db)
            j, other = divmod(v, db)
            if max(i, j) < m and max(k, other) < n:
                return (
                    (1 + self.delta) * int(u == v)
                    + left[i][j] * int(k == other)
                    + right[k][other] * int(i == j)
                ) / (m * n * self.normalizer)
            if max(i, j) < m and k == other == n + x:
                return self.K * e[i][j] / (m * self.normalizer)
            if max(k, other) < n and i == j == m + y:
                return self.K * f[k][other] / (n * self.normalizer)
            return 0

        return matrix(da * db, entry)


def make(loss):
    """Accept loss[x][y][a][b] as rationals. Check the needed conditions only."""
    loss = tuple(
        tuple(tuple(tuple(map(Q, line)) for line in block) for block in row)
        for row in loss
    )
    if not loss or not loss[0] or not all(loss[0]) or not all(row for row in loss):
        raise ValueError("Empty scenario")
    rows = tuple(len(row[0]) for row in loss)
    cols = tuple(len(block[0]) for block in loss[0])
    X, Y = len(rows), len(cols)
    if min(*rows, *cols) < 1 or any(len(row) != Y for row in loss):
        raise ValueError("Invalid setting or answer counts")
    r = [[Q(0)] * h for h in rows]
    c = [[Q(0)] * k for k in cols]
    qa, qb = order(X, max(rows)), order(Y, max(cols))
    m, n = qa**2, qb**2
    uniform = Q(0)
    choices = []
    for x, row in enumerate(loss):
        chosen = []
        for y, block in enumerate(row):
            h, k = rows[x], cols[y]
            if len(block) != h or any(len(line) != k for line in block):
                raise ValueError("Inconsistent answer counts")
            u = list(map(min, block))
            v = list(map(min, zip(*block, strict=True)))
            if min(u) != 0:
                raise ValueError("Shift each block to minimum zero")
            chosen.append((u.index(0), v.index(0)))
            for a, price in enumerate(u):
                r[x][a] += price
            for b, price in enumerate(v):
                c[y][b] += price
            for a, b in product(range(h), range(k)):
                if block[a][b] != max(u[a], v[b]):
                    raise ValueError("Cell exceeds both minima")
                uniform += block[a][b] * Q(
                    ((m + h - 1 - a) // h) * ((n + k - 1 - b) // k), m * n
                )
        choices.append(tuple(chosen))
    if any(len(set(row)) != 1 for row in r + c):
        raise ValueError("First-answer sums differ")
    S = sum(row[0] for row in r)
    if S <= 0 or S != sum(col[0] for col in c):
        raise ValueError("Ordered minima must agree and be positive")
    delta = S / (2 * uniform)
    bound = X * (m - 1) + m * Y * (n - 1)
    K = bound + Q(bound**2) / delta
    return Witness(loss, rows, cols, qa, qb, tuple(choices), S, uniform, delta, K)


def from_score(coefficients, beta):
    """Convert an upper score bound to the nonnegative loss convention."""
    loss = []
    limit = -Q(beta)
    for row in coefficients:
        shifted = []
        for block in row:
            top = max(Q(t) for line in block for t in line)
            limit += top
            shifted.append([[top - Q(t) for t in line] for line in block])
        loss.append(shifted)
    w = make(loss)
    if limit != w.S:
        raise ValueError("Supplied score bound differs from ordered optimum")
    return w


def proposal(record):
    """Sparse upper score bound in the PC-091397 proposal checker's format."""
    rows, cols = record["A"], record["B"]
    if not rows or not cols or any(type(k) is not int or k < 1 for k in (*rows, *cols)):
        raise ValueError("Answer counts must be positive integers")
    scores = [[[[Q(0)] * k for _ in range(h)] for k in cols] for h in rows]
    for x, y, a, b, t in record["coeff"]:
        if not (
            0 <= x < len(rows)
            and 0 <= y < len(cols)
            and 0 <= a < rows[x]
            and 0 <= b < cols[y]
        ):
            raise ValueError("Invalid setting or answer")
        scores[x][y][a][b] += Q(t)
    return from_score(scores, record["bound"])


def main():
    import argparse
    import json
    from pathlib import Path

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path, help="JSON score with A, B, coeff, bound")
    select = p.add_mutually_exclusive_group()
    select.add_argument(
        "--block",
        nargs=4,
        type=int,
        metavar=("X", "A", "Y", "B"),
        help="Diagonal output block for two fine labels",
    )
    select.add_argument(
        "--choi",
        nargs=3,
        type=int,
        metavar=("SIDE", "SETTING", "ANSWER"),
        help="Input terms by fine label for a reported answer (0 Alice, 1 Bob)",
    )
    select.add_argument("--table", nargs=2, type=int, metavar=("X", "Y"))
    args = p.parse_args()
    record = json.loads(args.input.read_text(), parse_float=Q)
    w = proposal(record)
    if args.block:
        x, a, y, b = args.block
        if not (
            0 <= x < len(w.rows)
            and 0 <= a < w.m
            and 0 <= y < len(w.cols)
            and 0 <= b < w.n
        ):
            p.error("Invalid fine labels")
        result = w.block(*args.block)
    elif args.choi:
        s, x, a = args.choi
        if not (
            s in (0, 1)
            and 0 <= x < len((w.rows, w.cols)[s])
            and 0 <= a < (w.rows, w.cols)[s][x]
        ):
            p.error("Invalid reported label")
        result = [
            dict(label=key, effect=value) for key, value in w.choi(s, x, a).items()
        ]
    elif args.table:
        x, y = args.table
        if not (0 <= x < len(w.rows) and 0 <= y < len(w.cols)):
            p.error("Invalid setting pair")
        result = w.table(x, y)
    else:
        score = sum(Q(t) * w.table(x, y)[a][b] for x, y, a, b, t in record["coeff"])
        margin = score - Q(record["bound"])
        if margin != w.S - w.loss_value() or margin <= 0:
            raise ArithmeticError("Score check failed")
        result = dict(
            wires=w.dimensions,
            fine_answers=(w.m, w.n),
            delta=w.delta,
            K=w.K,
            score=score,
            margin=margin,
        )
    print(json.dumps(result, default=str))


if __name__ == "__main__":
    main()
