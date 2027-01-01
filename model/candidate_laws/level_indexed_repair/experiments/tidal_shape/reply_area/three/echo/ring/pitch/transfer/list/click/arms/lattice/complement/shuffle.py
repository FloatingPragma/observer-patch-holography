"""Four-lag comparison on the measured sweep, a reshuffle and a fresh menu."""

from fractions import Fraction as F
from math import comb
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "even.py"))
B = E["G"]["B"]
C = B["C"]


def check():
    rows = sorted(tuple(40 * (x in (1, 2)) - 21 for x in w[::2]) for w in E["load"](64))
    table = C["table"]()[1]
    keys = sorted(table)
    v = [40 * ((p == 2) != (q == 2)) - 21 for _, _, p, q in map(table.get, keys)]
    norm = sum(x * x for x in v)
    assert len(v) == 80 and sum(v) == 0 and norm == 80 * 399
    commands = B["TEST"]
    assert len(set(commands)) == len(commands) == 36
    moves = [
        [
            keys.index(C["label"](k, (i,) + tuple(u for u in B["IDS"] if u != j)))
            for k in keys
        ]
        for i, j in commands
    ]
    paths = [[i] for i in range(80)]
    for move in moves:
        assert sorted(move) == list(range(80))
        for path in paths:
            path.append(move[path[-1]])
    assert all(p[-1] == p[0] for p in paths)
    assert rows == sorted(tuple(v[i] for i in p) for p in paths)

    # Sum over every subset of d cards, counting repeated displacements separately.
    # The shifts commute, so the order of a subset cannot affect the terminal label.
    assert all(a[b[i]] == b[a[i]] for a in moves for b in moves for i in range(80))
    partial = [v] + [[0] * 80 for _ in range(4)]
    for move in moves:
        for d in range(4, 0, -1):
            for i, j in enumerate(move):
                partial[d][i] += partial[d - 1][j]

    def product(z, den):
        return F(sum(x * y for x, y in zip(v, z, strict=True)), norm * den)

    sweep, shuffled, fresh = [], [], []
    h = v
    for d in range(5):
        sweep.append(
            F(sum(x * y for row in rows for x, y in zip(row, row[d:])), norm * (37 - d))
        )
        shuffled.append(product(partial[d], comb(36, d)))
        fresh.append(product(h, 36**d))
        h = [sum(h[m[i]] for m in moves) for i in range(80)]

    def reflection(c):
        return c[0] - 16 * c[1] + 80 * c[2] - 128 * c[3] + 64 * c[4]

    assert sweep[1] == shuffled[1] == fresh[1] == F(391, 3591)
    assert sweep[2] == -F(439, 2793) and fresh[2] == F(649, 32319)
    assert shuffled[2:] == [F(353, 25137), F(563, 142443), F(169, 92169)]
    assert reflection(shuffled) == -F(1263, 174097) and reflection(fresh) > 0
    direct = F(
        sum(
            (c - 8 * b + 8 * a) * (c - 8 * d + 8 * e)
            for row in rows
            for j in range(len(row) - 4)
            for a, b, c, d, e in [row[j : j + 5]]
        ),
        norm * 33,
    )
    assert direct == -F(1071, 209)
    print("fixed order, five-reading windows", direct)
    for name, c in [("sweep", sweep), ("shuffle", shuffled), ("fresh", fresh)]:
        print(name, *c, "lag polynomial", reflection(c))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
