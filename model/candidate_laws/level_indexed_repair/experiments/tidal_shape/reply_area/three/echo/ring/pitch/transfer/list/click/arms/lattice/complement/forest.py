"""Predict last payments and a later bill across the six workers on stopped copies."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "discharge.py"))
G, IDS, DOORS = D["G"], D["IDS"], D["DOORS"]
R = range(6)
T = ((2, 1), (1, 1))


def residue(g):
    u = (18, 7, 3, 2, 3, 7)
    assert tuple(3 * u[i] - u[i - 1] - u[(i + 1) % 6] for i in R) == (40, 0, 0, 0, 0, 0)
    return tuple(sum(u[i - j] * x for j, x in enumerate(g)) % 40 for i in R)


def direction(i, d):
    v = DOORS[i][d]
    return "R" if v == IDS[(i + 1) % 6] else "L" if v == IDS[i - 1] else "O"


def bits(s):
    return tuple(int(a == "R") for a in s)


def forecast():
    plans = list(G["B"]["openings"]().values())
    classes = {
        residue(tuple(p.count(v) + t * (v in (8, 23)) for v in IDS))
        for p in plans
        for t in range(24, 28)
    }
    assert len(classes) == 320
    hands = {
        "".join(q): tuple(
            (next(d for d in range(3) if direction(i, d) == q[i]) + 1) % 3 for i in R
        )
        for q in product("LOR", repeat=6)
        if "O" in q and "RL" not in "".join(q + q)
    }
    assert len(hands) == 320
    return {s: D["probe"](h, (0, 3)) for s, h in hands.items()}


def read(m, priority, stops):
    raw = decompress((HERE / f"shift{m}.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == G["DIGEST"][m]
    books = iter(r for r in json.loads(raw) if r[0] == priority)
    rows = []
    plans = []
    for pace, pr, plan, cases in stops:
        if (pace, pr) != (m, priority):
            continue
        flag, g, _, r, _ = next(books)
        plans.append(tuple(plan))
        assert (flag, g) == (pr, plan) and len(cases) == 4
        for t, (cuts, pages) in enumerate(cases, 24):
            a, b = (D["bill"](p, pr) for p in pages)
            words = [bytes.fromhex(x[: 2 * k]) for x, k in zip(r, cuts, strict=True)][
                1:7
            ]
            for i, v in [(0, 19), (3, 40)]:
                assert words[i].count(3 + D["P"]["slots"](pr)[IDS[i]].index(v)) == t
            balance = Counter(plan)
            balance.update({8: t, 23: t})
            s = ""
            for i, w in enumerate(words):
                past = [x for x in w if x < 3]
                assert past and all(y == (x + 1) % 3 for x, y in zip(past, past[1:]))
                assert past[0] == D["P"]["FIRST"][i + 1]
                n = D["counts"](a)[i]
                more = Counter((past[-1] + j + 1) % 3 for j in range(n))
                assert tuple(more[d] for d in range(3)) == a[3 * i : 3 * i + 3]
                balance[IDS[i]] -= len(past) + n
                for d, dest in enumerate(DOORS[i]):
                    balance[dest] += past.count(d) + more[d]
                s += direction(i, (past[-1] + n) % 3)
            assert all(balance[v] == 0 for v in IDS)
            rows.append((s, b))
    assert next(books, None) is None and len(rows) == len(dict(rows)) == 320
    assert Counter(plans) == Counter(G["B"]["openings"]().values())
    return dict(rows)


def check(data):
    count = Counter(bits(s) for s in data)
    for x in product((0, 1), repeat=6):
        assert count[x] == prod(T[x[i - 1]][x[i]] for i in R) - int(len(set(x)) == 1)
    # C(3) in the unconditioned panel, using the same orientation at both ends.
    assert sum(x[0] * n for x, n in count.items()) == 88
    assert sum(x[0] * x[3] * n for x, n in count.items()) == 24
    assert DOORS[3][2] == 38
    result = []
    for a in (0, 1):
        rows = [
            (bits(s), b)
            for s, b in data.items()
            if tuple(bits(s)[i] for i in (5, 0, 1)) == (a, 1 - a, a)
        ]
        expected = {}
        for l, c, r in product((0, 1), repeat=3):
            expected[l, c, r] = T[a][l] * T[l][c] * T[c][r] * T[r][a]
        assert Counter(x[2:5] for x, b in rows) == expected
        result.append(
            (
                len(rows),
                sum(x[2] for x, b in rows),
                sum(x[3] for x, b in rows),
                sum(x[2] * x[4] for x, b in rows),
                sum(b[11] > 0 for x, b in rows),
            )
        )
    assert result == [(34, 8, 9, 2, 15), (13, 5, 4, 2, 8)]
    return result


def main():
    prediction = forecast()
    result = check(prediction)
    stops = D["records"]()
    for m in (59, 83):
        for pr in (False, True):
            data = read(m, pr, stops)
            assert data == prediction and check(data) == result
            print(m, pr, len(data), result)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
