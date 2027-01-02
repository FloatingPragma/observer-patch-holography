"""Blind 23's payer word, predict its return, then score on the stored streams."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import product
from json import loads
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "standalone.py"))
SITES = tuple(R["DOORS"])
SIDE = (2, 6, 1)


def receipts(words):
    return sum(x >= 3 for word in words for x in word)


def exits(words):
    # Collection at this worker only. Door 2 goes back to the neighbour.
    return tuple(R["leaf"](w) for w in words)


def blocks(x):
    return tuple(sum(x[i : i + 4]) for i in range(0, 20, 4))


def cross(x, y):
    return sum(a * b for a, b in zip(blocks(x), blocks(y), strict=True))


def side(w21, w38, y):
    return receipts(w21[5:6]), receipts(w38[4:16]), sum(map(abs, y[:8]))


def target(words, reverse):
    slots = R["SLOTS"][reverse, 23]
    payers = [slots[x - 3] for word in words for x in word if x >= 3]
    assert len(payers) == 9 and payers.count(40) == 1
    return payers.index(40) + 1


def census():
    examples = []
    one, both = defaultdict(list), defaultdict(list)
    old = Counter()
    for h in product(range(3), repeat=8):
        if not R["cleared"](h):
            continue
        hand = dict(zip(SITES, h, strict=True))
        rows = [R["pay"](hand, u) for u in R["BLOCK"] * 5]
        assert tuple(hand.values()) == h
        w = {u: [r[u] for r in rows] for u in (19, 21, 23, 38, 40)}
        x, y = exits(w[19]), exits(w[40])
        for v in (x, y):
            assert sorted(blocks(v)) == [-1, 0, 0, 0, 1]
            assert sum(map(abs, v)) == 2
        z, j = cross(x, y), target(w[23], False)
        one[y].append(j)
        both[x, y].append(j)
        q = side(w[21], w[38], y)
        examples.append((q, z, j))
        if q == SIDE:
            common = sum(bool(a and b) for a, b in zip(blocks(x), blocks(y)))
            assert common == z and (abs(y[0]) == z)
        # Alternate comparison using two receipt counts at 23, with payers masked.
        if (receipts(w[23][8:12]), receipts(w[23][10:14]), sum(y[:8])) == (2, 1, -1):
            old[z, j] += 1
    assert len(examples) == 2080
    assert old == {(-1, 5): 2, (0, 7): 2, (1, 5): 2, (2, 5): 2}
    subset = Counter((z, j) for q, z, j in examples if q == SIDE)
    assert subset == {(0, 7): 8, (1, 5): 4}
    print("Equal side counts, (cross product, receipt):", dict(subset))
    for i, answers in enumerate(({5, 6, 7}, {2, 3, 5, 6, 7, 8, 9}, {4, 7, 8})):
        other = {
            j for q, z, j in examples if z == 0
            and all(q[k] == SIDE[k] for k in range(3) if k != i)
        }
        assert other == answers
        print("Without count at", (21, 38, 40)[i], "at zero cross product:", sorted(other))
    assert Counter(len(set(v)) for v in one.values()) == {1: 71, 2: 31, 3: 8}
    assert Counter(len(set(v)) for v in both.values()) == {1: 1193, 2: 37}
    pair = next(
        v for (x, y), v in both.items()
        if [(i, a) for i, a in enumerate(x, 1) if a] == [(4, 1), (9, -1)]
        and [(i, a) for i, a in enumerate(y, 1) if a] == [(6, 1), (11, -1)]
    )
    assert sorted(pair) == [2, 9]
    return one


def column(rows, u):
    i = SITES.index(u)
    return [bytes.fromhex(row[i]) for row in rows]


def forecast(record):
    # Only 19 and 40, plus two receipt counts at 21 and 38. No reading at 23.
    assert len(record) == 1092
    groups = [record[i : i + 20] for i in range(0, 1092, 21)]
    pairs = [(exits(column(g, 19)), exits(column(g, 40))) for g in groups]
    x, y = pairs[25]
    q = side(column(groups[25], 21), column(groups[25], 38), y)
    assert q == SIDE
    rest = sum(cross(p, r) for i, (p, r) in enumerate(pairs) if i != 25)
    assert rest == -1
    squares = []
    for sign in (1, -1):
        v = [a + sign * b for p, r in pairs for a, b in zip(blocks(p), blocks(r))]
        assert len(v) == 260 and sum(v) == 0
        squares.append(sum(a * a for a in v))
    delta = squares[0] - squares[1]
    assert delta % 4 == 0
    z = delta // 4 - rest
    assert z == cross(x, y)
    return {0: 7, 1: 5}[z], y, tuple(squares)


def check():
    if not __debug__:
        raise SystemExit("Enable assertions")
    one = census()
    raw = decompress((HERE / "streams.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == R["DIGEST"]
    runs = loads(raw)
    assert [key for key, *_ in runs] == [
        [rev, 0, 0, cmd, 113, 118] for rev in (False, True) for cmd in (0, 1)
    ]
    assert R["PLACEMENTS"] == ((26, 52), (), (25, 52))
    scored = Counter()
    for key, main, _, shifted in runs:
        assert main[:524] == shifted[:524] and main[546:] == shifted[546:]
        for record in (main, shifted):
            predicted, y, squares = forecast(record)
            # Unmask the recipient only after computing the prediction.
            words = column(record[525:545], 23)
            j = target(words, key[0])
            assert predicted == j
            assert (receipts(words[8:12]), receipts(words[10:14]), sum(y[:8])) == (2, 1, -1)
            assert set(one[y]) == {j} and len(one[y]) == {5: 23, 7: 9}[j]
            scored[squares, j] += 1
    assert scored == {((208, 208), 5): 4, ((206, 210), 7): 4}
    print("Stored streams, (squares, receipt):", dict(scored))


if __name__ == "__main__":
    check()
