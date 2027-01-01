"""Recover unknown one- and two-step increment frequencies from reported circulations."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import pairwise, product
import json
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = HERE.parents[1]
C = run_path(str(HERE.parent / "check.py"))
R = C["R"]
GRID = tuple(product(range(3), repeat=2))
CHOICES = tuple(product(GRID, repeat=2))
EXTRA = ((1, 1, 1), (1, 1, 2), (1, 1, 5), (1, 1, 9), (1, 2, 5))
XYZ = {s: C["forecast"](s) for s in GRID}
Q = {s: C["square"](XYZ[s]) for s in GRID}
VALUES = sorted(set(Q.values()))


def add(x, y):
    return ((x[0] + y[0]) % 3, (x[1] + y[1]) % 3)


def table(length, sign=False):
    """Column j counts outputs for word j over the nine possible initial readings."""
    commands = tuple(product(GRID, repeat=length))
    rows = {k: [0] * len(commands) for k in product(VALUES, repeat=length + 1)}
    if sign:
        rows.update({k + (1,): [0] * len(commands) for k in EXTRA})
    for j, seq in enumerate(commands):
        for start in GRID:
            s = start
            reading = (Q[s],)
            for d in seq:
                s = add(s, d)
                reading += (Q[s],)
            rows[reading][j] += 1
            if sign and reading in EXTRA and XYZ[start][0] > 0:
                rows[reading + (1,)][j] += 1
    return rows


def solve(rows, counts):
    """Exact integer row operations. A missing pivot leaves the inverse undetermined."""
    n = len(next(iter(rows.values())))
    basis = {}
    for k, coeff in rows.items():
        v = coeff + [counts[k]]
        for j, b in basis.items():
            if v[j]:
                v = [b[j] * x - v[j] * y for x, y in zip(v, b, strict=True)]
                scale = gcd(*v)
                if scale > 1:
                    v = [x // scale for x in v]
        if not any(v[:-1]):
            assert not v[-1]
            continue
        basis[next(j for j, x in enumerate(v) if x)] = v
    if len(basis) < n:
        return len(basis), None
    out = [F(0)] * n
    for j, b in reversed(basis.items()):
        out[j] = (b[-1] - sum(x * y for x, y in zip(b[:-1], out, strict=True))) / b[j]
    assert all(x >= 0 and x.denominator == 1 for x in out)
    return n, tuple(map(int, out))


def predict(circulations):
    """Keep Q, with one additional sign on the first report in five triple cells."""
    q = list(map(C["square"], circulations))
    pair = Counter(pairwise(q[:-1]))
    counts = Counter()
    for i, k in enumerate(zip(q[:-2], q[1:-1], q[2:], strict=True)):
        counts[k] += 1
        if k in EXTRA and circulations[i][0] > 0:
            counts[k + (1,)] += 1
    r1, one = solve(table(1), pair)
    r2, two = solve(table(2, True), counts)
    assert (r1, r2) == (9, 81)
    assert sum(one) == sum(two) == (len(q) - 2) // 9
    return (
        dict(zip(GRID, one, strict=True)),
        dict(zip(CHOICES, two, strict=True)),
        tuple(counts[k + (1,)] for k in EXTRA),
    )


def check(mount, source, data, leaves, doors, code, calibration):
    words = data[mount]["words"]
    observed, _ = C["read_leaves"](
        tuple(bytes.fromhex(words[str(v)]) for v in leaves), doors, *calibration
    )
    one, two, splits = predict(observed)
    # No reader of N's word or donor names was used for the inverse.
    answers = R["decode"](bytes.fromhex(words[str(R["N"])]), code)
    own = [R["reading"](R["BEGIN"])] + [R["reading"](s) for s, _ in answers]
    pair = Counter(pairwise(own[:-1]))
    triple = Counter(zip(own[:-2], own[1:-1], own[2:], strict=True))
    assert len(own) == len(observed)
    for s in GRID:
        for d, e in CHOICES:
            t = add(s, d)
            assert pair[s, t] == one[d]
            assert triple[s, t, add(t, e)] == two[d, e]
    # Check the recovered law against the two designs only after scoring.
    size = 16 if source == "independent" else 48
    c = tuple(one[d] // size for d in GRID)
    assert c == (
        (4, 3, 3, 1, 1, 1, 1, 1, 1) if size == 16 else (16, 7, 7, 1, 4, 4, 1, 4, 4)
    )
    assert all(two[d, e] == one[d] * one[e] // (size * size) for d, e in CHOICES)
    assert splits == ((40, 16, 20, 6, 6) if size == 16 else (600, 120, 216, 84, 19))
    print(mount, source, len(own) - 2, "windows", c, splits)


# A stationary correlated control. Rows and columns in lexicographic increment order.
H = (
    (0, 0, 0, 0, 0, 0, 0, 0, 0),
    (0, 1, 0, -1, 0, 0, -1, 0, 1),
    (0, 0, -1, 0, 1, 0, -1, 1, 0),
    (0, 1, 1, -1, 0, 0, 0, 0, -1),
    (0, 0, -1, 0, 0, 0, 1, 0, 0),
    (0, -1, 0, 0, 0, 1, 0, 0, 0),
    (0, 0, 1, 0, -1, -1, 1, 0, 0),
    (0, 0, 0, 1, 0, 0, 0, -1, 0),
    (0, -1, 0, 1, 0, 0, 0, 0, 0),
)


def rival():
    base = table(2)
    assert solve(base, Counter()) == (76, None)
    assert all(sum(row) == 0 for row in (*H, *zip(*H, strict=True)))
    diff = sum(H, ())
    for k, row in table(2, True).items():
        shift = sum(a * b for a, b in zip(row, diff, strict=True))
        if len(k) == 3:
            assert shift == 0
        if k == (1, 1, 2, 1):
            assert shift == -2
    c = (4, 3, 3, 1, 1, 1, 1, 1, 1)

    def lag_three(change):
        joint = [[c[i] * c[j] + change * H[i][j] for j in range(9)] for i in range(9)]
        assert min(map(min, joint)) >= 0
        corr = F(0)
        for i, j, k in product(range(9), repeat=3):
            offset = add(add(GRID[i], GRID[j]), GRID[k])
            moments = sum((Q[s] - 4) * (Q[add(s, offset)] - 4) for s in GRID)
            corr += F(joint[i][j] * joint[j][k] * moments, 4096 * c[j] * 98)
        return corr

    assert lag_three(0) == F(5521, 200704)
    assert lag_three(1) == F(955, 28672)


def main():
    rival()
    R["panel"]()
    training = json.loads(decompress((CLOCK / "records.json.gz").read_bytes()))
    raw = decompress((CLOCK / "later.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == C["LATER"]
    paired = run_path(str(CLOCK / "half_step/read.py"))["load"]()
    code = R["table"]()
    for mount, lab in R["LAB"]["read"]("books.json.gz").items():
        leaves = C["LEAVES"]
        doors = tuple(lab["chart"][str(v)][0].index(R["N"]) for v in leaves)
        calibration = C["train"](training[mount]["tickets"], doors)
        for label, data in (("independent", json.loads(raw)), ("paired", paired)):
            check(mount, label, data, leaves, doors, code, calibration)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
