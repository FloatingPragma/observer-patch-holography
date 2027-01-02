"""Read the four successive signed contributions on continuous 1486 streams."""

from collections import Counter
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "central.py"))
R = C["R"]
P = run_path(str(HERE / "acquire_stream.py"))
DIGEST = "a24d9db426e0a64ede51c8fdab3e5021a15215f926d459c218bf7d069a5ea532"
CENTRE = (21, 38, 10, 3)
LEAVES = (0, 7)
IDS = C["IDS"]
FUND = {u: tuple(int(u == v) for v in IDS) for u in IDS}
MOVE = {u: R["pair_sum"](w) for u, w in FUND.items()}


def readings(pair):
    x, y = pair
    return x + y, x - y


def moments(rows):
    """Both sets of four means and upper triangles, less target, in counts."""
    columns = list(zip(*rows, strict=True))
    assert len(columns) == 8 and len(rows) % 5 == 0
    values = [sum(c) for c in columns]
    for i in range(8):
        for j in range(i, 4 * (1 + i // 4)):
            values.append(
                sum(x * y for x, y in zip(columns[i], columns[j], strict=True))
                - int(i == j) * (len(rows) // 5)
            )
    return tuple(values)


def concatenate(scores):
    return tuple(sum(col) for col in zip(*scores, strict=True))


def native(h, priority, placement, records):
    order = R["PLAN"]["slots"](priority)
    starts = set()
    rows = []
    for k, (u, record) in enumerate(zip(P["program"](placement), records, strict=True)):
        seq = tuple(map(bytes.fromhex, record))
        j = k % 21
        q = R["number"](h)
        if j < 20 and j % 4 == 0:
            starts.add(q)
            current = []
        h = C["inspect"](seq, h, FUND[u], order)
        assert R["number"](h) == R["added"](q, MOVE[u])
        if j < 20:
            assert u == CENTRE[j % 4]
            pair = tuple(seq[i].count(0) - seq[i].count(1) for i in LEAVES)
            current.append(readings(pair))
            if j % 4 == 3:
                rows.append(tuple(x for col in zip(*current, strict=True) for x in col))
        else:
            assert u == (19 if k // 21 + 1 in placement else 40)
    assert len(records) == 1092 and len(rows) == 260
    return h, len(starts), moments(rows)


def group(q, hands):
    start = q
    rows = []
    for _ in range(5):
        row = []
        for u in CENTRE:
            t = R["added"](q, MOVE[u])
            row.append(
                readings(
                    tuple(int(hands[t][i] == 1) - int(hands[q][i] == 1) for i in LEAVES)
                )
            )
            q = t
        rows.append(tuple(x for col in zip(*row, strict=True) for x in col))
    assert q == start
    return moments(rows)


def predict(scores, q, placement):
    a, b = q
    blocks = []
    for k in range(1, 53):
        blocks.append(scores[a % 208, b])
        a += 32 if k in placement else 72
        b = 1 - b
    return concatenate(blocks)


def total(v):
    # Sum of squared block totals, adding each off-diagonal term twice.
    assert sum(v[:4]) == sum(v[4:8]) == 0
    x, y = tuple(
        208 + sum(v[start + k] * (1 if k in (0, 4, 7, 9) else 2) for k in range(10))
        for start in (8, 18)
    )
    assert x + y == 416
    return x, y


def theory():
    assert MOVE[40] == (72, 1) and MOVE[19] == (32, 1)
    hands = {R["number"](h): h for h in product(range(3), repeat=8) if R["forest"](h)}
    assert len(hands) == 2080
    base = Counter()
    scores = {}
    for q, h in hands.items():
        a, b = q
        base[a % 8] += C["phi"](h)
        if a < 208:
            scores[q] = group(q, hands)
    assert base == {k: -1300 for k in range(8)}
    assert len(scores) == 416
    primary, control, shift = P["PLACEMENTS"]
    assert primary == (26, 52) and not control and shift == (25, 52)
    shifts = Counter()
    for q in scores:
        assert not any(predict(scores, q, primary))
        v = predict(scores, q, control)
        assert all(v[:8]) and not any(v[8:])
        w = predict(scores, q, shift)
        assert any(w)
        shifts[total(w)[0] - 208] += 1
    assert shifts == {0: 152, 2: 84, -2: 84, 4: 44, -4: 44, 6: 4, -6: 4}
    winners = [
        p
        for p in combinations(range(1, 53), 2)
        if all(not any(predict(scores, q, p)) for q in scores)
    ]
    assert winners == [primary]
    print("All 1326 allocations of the timing grants. Universal passes", winners)
    return scores


def check():
    scores = theory()
    streams = R["loads"](HERE / "streams.json.gz", DIGEST)
    starts = C["BOOK"]["archives"]()
    assert [tuple(key) for key, *_ in streams] == P["KEYS"]
    for key, *trials in streams:
        h = starts[tuple(key)]
        q = R["number"](h)
        end = []
        for placement, records in zip(P["PLACEMENTS"], trials, strict=True):
            final, n, v = native(h, key[0], placement, records)
            assert v == predict(scores, q, placement)
            assert n == ({(26, 52): 260, (): 130, (25, 52): 255}[placement])
            if placement == (25, 52):
                assert total(v) == (206, 210)
                assert v[:4] == (1, -1, -3, 3)
            else:
                assert total(v) == (208, 208)
                if not placement:
                    assert v[:4] == (36, 4, -4, -36)
            end.append(final)
            print(
                key[0],
                key[3],
                placement,
                "starts",
                n,
                "column totals",
                v[:4],
                "total squares",
                total(v),
                "largest matrix residual",
                max(map(abs, v[8:])),
            )
        assert end[0] == end[2]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
