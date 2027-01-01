"""Price a fresh request, recover its two tickets and test a common clock."""

from collections import defaultdict, deque
from gzip import decompress
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[6] / "relay_work"
R = run_path(str(BASE / "replies.py"))
B = run_path(str(HERE / "read.py"))
IDS = R["IDS"]
assert tuple(B["ids"]) == IDS
SHA = "a170fa17569d379c5da470ac54c27a78942be120979c7dc59caa91cde84710b1"


def read(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def trace(order, flip, raw, marks):
    slots = R["P"]["slots"](True)
    slots[23] = order
    if flip:
        slots[21] = (8, 38)
    books = dict(zip(IDS, map(bytes.fromhex, raw), strict=True))
    due = defaultdict(deque)
    for u, word in books.items():
        for j, op in enumerate(word, 1):
            if op < 3:
                v = R["NEAR"][u][op]
                if v != 42:
                    due[u, v].append(j)
    src = {}
    paid = []
    for u, word in books.items():
        row = []
        for j, op in enumerate(word, 1):
            if op >= 3:
                v = slots[u][op - 3]
                k = due[v, u].popleft()
                src[u, j] = v, k
                row.append((j - 1, IDS.index(v), k - 1))
        paid.append(row)
    assert not any(due.values())
    known = B["replay"](paid)
    for u, v, got in ((38, 21, marks[0]), (21, 38, marks[1])):
        assert got == [x[IDS.index(v)] for x in known[IDS.index(u)][1:]]
    return books, src, slots, dict(zip(IDS, (x[1:] for x in known), strict=True))


def price(cut, pos, cost, slots, n):
    length, fees, pages = cut
    assert length == pos
    assert fees == [0] * (6 - cost) + [1] * cost
    expected = {"38": bytes((n + j) % 3 for j in range(6)).hex()}
    for v in (21, 23):
        expected[str(v)] = bytes([3 + slots[v].index(38)] * 2).hex()
    assert pages == expected


def check_arm(row):
    order, flip, g, m, grants, before, after, raw, marks = row
    b, p, slots, _ = trace(order, flip, raw, marks)
    assert b[38][:9] == bytes(map(int, "334203132"))
    assert R["NEAR"][38][b[38][8]] == 42
    n = (g or 0) + m
    expected = [[8, [g]]] if g else []
    if g is not None and g < 2:
        expected.append([9 + g, [2 - g]])
    assert grants == expected
    cost = sum(before[1])
    # In the funded menu the first bill alone predicts the reply.
    forecast = 5 + int(g is not None and cost == 6)
    assert marks[0][:6] == [0, 0, 2, 2, 2, forecast]
    assert cost == (6 if g is None else 4 + n)
    pos = 9 + n
    price(before, pos, cost, slots, n)
    price(after, pos + 1, cost - 1, slots, n)
    assert b[38][9:pos] == bytes(range(n))
    assert p[38, pos + 1] == (21, 10 + int(n == 2))
    if n == 2:
        assert p[21, 5 + flip] == (38, 7)
        assert p[21, 6 - flip] == (8, 16)
        late = flip or g != 2
        assert p[21, 9 + late] == (38, 11)
        assert p[21, 10 - late] == (8, 23)
        assert marks[1][5] == 5
    return b, p


def check():
    cases = set(product(permutations((10, 38, 40)), (False, True)))
    arms = {(None, 0)} | {(g, m) for g in range(3) for m in range(3 - g)}
    missing = set(product(cases, arms))
    groups = defaultdict(dict)
    for row in read(HERE / "ping.json.gz", SHA):
        order, flip, g, m = row[:4]
        key = tuple(order), flip
        missing.remove((key, (g, m)))
        b, p = check_arm(row)
        groups[key][g, m] = b, p, row[-1]
    assert not missing
    for (order, flip), group in groups.items():
        early, mid, late = (group[g, 2 - g] for g in (2, 1, 0))
        for x, y, first, second in (
            (early, late, True, True),
            (early, mid, False, True),
            (mid, late, True, False),
        ):
            visible = set()
            if first and order.index(38) < order.index(40):
                visible.add(23)
            if second and not flip:
                visible.add(21)
            assert {u for u in IDS if x[0][u] != y[0][u]} == visible
            assert x[2][0] == y[2][0] and (x[2][1] != y[2][1]) == (21 in visible)
        # Same native books and reports through entry 9 before the choice.
        for u, limit in ((38, 9), (21, 9)):
            assert (
                len(
                    {
                        group[g, m][0][u][:limit]
                        for g, m in ((None, 0), (0, 0), (0, 1), (0, 2))
                    }
                )
                == 1
            )
    spans = read(BASE / "spans.json.gz", R["C"]["SHA"])
    assert len(spans) == 168
    for order, _, _, _, raw in spans:
        b, _, p = R["parse"](order, raw)
        ref = groups[tuple(order), False][None, 0][0]
        assert b[38][:10] == ref[38][:10] and b[21][:10] == ref[21][:10]
        assert p[38, 10] == (21, 10)
    return groups


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    print("84 settings, both bills and the mark on receipt six. 168 source prefixes.")
