"""Which first-return clocks recover changes on the six-program menu?"""

from collections import Counter, defaultdict
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TIMED = run_path(str(HERE / "timed.py"))
CLOCK = run_path(str(HERE / "reverse_clock.py"))
R = TIMED["R"]
A, L, S, T = (R[key] for key in ("A", "L", "S", "OPTIONS"))
X, Y = (0, 1, 1, 0), (2, 1, 1, 2)
SHIFT = {(X, (33, 3)): 1, (X, (7, 3)): -1, (Y, (33, 0)): -1, (Y, (7, 0)): 1}


def measure():
    raw = gzip.decompress(R["OUT"].read_bytes())
    assert sha256(raw).hexdigest() == R["DIGEST"]
    rows, paths = R["inspect"](raw)
    m = R["missing"](rows, (33, 7))
    assert all(m[s, c] == m[s, (c[0], 3 - c[1])] for s, c in product(S, T))
    assert [m[k] for k in SHIFT] == [0, 0, 0, 1]
    assert sum(v * m[k] for k, v in SHIFT.items()) == 1
    for c in (33, 7):
        x, y = (X, (c, 3)), (Y, (c, 0))
        assert paths[y] == paths[x][-1:] + paths[x][:-1]
        assert all(rows[x][A.index(j)] == rows[y][A.index(j)] for j in (7, 33))
    assert len({(t[0], p) for (s, t), lst in paths.items() for p in lst}) == 87
    inside = Counter()
    for k, z in SHIFT.items():
        for p in paths[k]:
            inside[k[1][0], p] += z
    assert not any(inside.values())
    answers = {}
    for s, a, b in product(S, T, T):
        pair = rows[s, a], rows[s, b]
        answers[s, a, b] = tuple(CLOCK["trips"](pair, u, 0) for u in L)
    return rows, answers, paths, m


def check_transfer(rows, answers):
    for c in (33, 7):
        records = {answers[s, (c, j), b] for (s, j), b in product(((X, 3), (Y, 0)), T)}
        assert len(records) == 1
        rec = records.pop()
        assert tuple(x[0][1] for x in rec) == (int(c == 7), 0, 2)
    # Check the contribution of a change to either position in an adjacent pair.
    symbols = {
        key: {h: TIMED["signed"](h, w) for h, w in zip(A, row, strict=True)}
        for key, row in rows.items()
    }
    changes = defaultdict(lambda: [Counter(), Counter()])
    for s, a, b in product((X, Y), T, T):
        x, y = SHIFT.get((s, a), 0), SHIFT.get((s, b), 0)
        assert answers[s, a, b] == answers[s, a, T[0]]
        for key, event in TIMED["readouts"](symbols[s, a], symbols[s, b]):
            changes[key][0][event] += x + y
            changes[key][1][event] += x * y
    moved = {
        k
        for k, (linear, q) in changes.items()
        if any(linear.values()) or any(q.values())
    }
    assert moved == {("issues", 9)}

    def early(s, a, b):
        return answers[s, a, b][0][0][1] == 0

    for s, r in ((X, 1), (Y, 2)):
        assert sum(early(s, a, T[0]) for a in T) == r
    assert sum(early(s, a, b) and L[s[0]] == 33 for s, a, b in answers) == 252
    assert (
        sum(early(s, a, b) and early(s, b, c) for s, a, b, c in product(S, T, T, T))
        == 2802
    )
    print(
        "All leaf return lists, both hub launch scores and 87 paths fixed. Missed share +v."
    )


def reports(answers):
    column = {}
    origins = defaultdict(set)
    cells = defaultdict(set)
    for k, r in answers.items():
        s, a, b = k
        # First question at each leaf. Two signed-entry counts at its endpoints.
        counts = tuple(j for leaf in r for j in leaf[0][2:])
        item = (s[0], counts)
        column[k] = item
        cells[s, item].add(a)
        origins[item].add(s)
    assert len(cells) == 576 and len(origins) == 420
    assert all(len(v) == 1 for v in cells.values())
    assert (
        min(
            sum(len(origins[column[s, a, b]]) == 1 for a, b in product(T, T)) for s in S
        )
        == 6
    )
    return column


def deletion(column, m):
    for i in range(6):
        groups = defaultdict(set)
        for (s, a, b), (_, c) in column.items():
            groups[s, c[:i] + c[i + 1 :]].add(m[s, a])
        assert any(len(g) > 1 for g in groups.values())


def rank(cols):
    pivots = {}
    for w in cols:
        v = {q: Fraction(z) for q, z in w.items() if z}
        while v:
            i = min(v)
            c = v[i]
            if i not in pivots:
                pivots[i] = {q: z / c for q, z in v.items()}
                break
            for q, z in pivots[i].items():
                y = v.get(q, 0) - c * z
                if y:
                    v[q] = y
                else:
                    v.pop(q, None)
    return len(pivots)


def jacobian(column):
    # First five programs against the sixth at each opening.
    # Common derivative factors suppressed within each type of reading.
    for s, a in product(S, T[:-1]):
        w = Counter()
        for b in T:
            for t, z in ((a, 1), (T[-1], -1)):
                w[column[s, t, b]] += z
                w[column[s, b, t]] += z
        yield s, a, w


def full_rank(column):
    assert rank(w for _, _, w in jacobian(column)) == 270
    print(
        "420 pooled reports, 270 independent derivatives. At least 6 of 36 pairs identify each opening."
    )


def with_opening(answers, paths, m):
    # Keep the three waits jointly with the full opening. Add the 51 path means.
    waits = {k: (0, k[0], tuple(v[0][1] for v in row)) for k, row in answers.items()}
    wcols = []
    for s, a, c in jacobian(waits):
        c.update((1, p) for p in paths[s, a])
        c.subtract((1, p) for p in paths[s, T[-1]])
        wcols.append(c)
    assert rank(wcols) == 200
    for c, (s, a) in zip(wcols, product(S, T[:-1]), strict=True):
        c[2,] = m[s, a] - m[s, T[-1]]
    assert rank(wcols) == 200
    print(
        "Adding the missed share to opening-specific joint waits and 51 path means leaves rank 200."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    rows, answers, paths, m = measure()
    check_transfer(rows, answers)
    column = reports(answers)
    deletion(column, m)
    full_rank(column)
    with_opening(answers, paths, m)
