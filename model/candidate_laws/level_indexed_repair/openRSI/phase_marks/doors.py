"""How many messages can be read from the first eight doors after clearance?"""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

LAW = Path(__file__).resolve().parents[2]
TIDE = LAW / "experiments/tidal_shape"
EX = TIDE / "reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange"
PLAN = run_path(str(EX / "fit.py"))["P"]
IDS = PLAN["IDS"]
LINKS = tuple(
    tuple(IDS.index(v) if v != 42 else 8 for v in row) for row in PLAN["NEAR"]
)
PAY = (32, 96, 63, 93, 216, 483, 193, 72, 0)
BIT = (1, 1, 0, 1, 1, 1, 0, 1, 0)
TURN = tuple(row.count(8) for row in LINKS)
DRIVE = (0, 103, 104, -104)


def loads(raw, gain):
    measured = decompress(raw.read_bytes())
    assert sha256(measured).hexdigest() == gain
    return json.loads(measured)


def lap(a):
    return tuple(3 * a[i] - sum(a[v] for v in row) for i, row in enumerate(LINKS))


def forest(next_door):
    last = [row[p - 1] for row, p in zip(LINKS, next_door, strict=True)]
    for i in range(8):
        u = i
        for _ in range(8):
            if u == 8:
                break
            u = last[u]
        if u != 8:
            return False
    return True


def pair_sum(weights):
    return tuple(
        sum(a * b for a, b in zip(weights, w[:8], strict=True)) % m
        for w, m in ((PAY, 1040), (BIT, 2))
    )


def number(doors):
    # Partial turns from door zero through the predecessor of each next door.
    divergence = [0] * 9
    for i, h in enumerate(doors):
        for v in LINKS[i][:h]:
            divergence[i] += 1
            divergence[v] -= 1
    return pair_sum(divergence[:8])


def added(x, y):
    return ((x[0] + y[0]) % 1040, (x[1] + y[1]) % 2)


def advance(doors, grants):
    # Legal serial order, used only as an independent check of door totals.
    active = [i for i, n in enumerate(grants) for _ in range(n)]
    h = list(doors)
    n = [0] * 8
    while active:
        i = active.pop()
        j = LINKS[i][h[i]]
        h[i] = (h[i] + 1) % 3
        n[i] += 1
        if j != 8:
            active.append(j)
    return tuple(h), tuple(n)


def alphabet():
    assert lap(PAY) == (0, 0, 0, 0, 0, 1040, 0, 0) and not any(x % 2 for x in lap(BIT))
    table = {}
    for h in product(range(3), repeat=8):
        if not forest(h):
            continue
        key = number(h)
        assert key not in table
        table[key] = h
        assert advance(h, TURN) == (h, (3,) * 8)
        a, x = advance(h, (3, 0, 0, 0, 0, 4, 0, 0))
        b, y = advance(h, (0, 0, 0, 0, 0, 0, 4, 3))
        assert a == b and tuple(i - j for i, j in zip(x, y, strict=True)) == (
            3,
            0,
            0,
            0,
            0,
            3,
            -3,
            -3,
        )
    assert len(table) == 2080 and sum(TURN) == 8
    # Choose one explicit word per reachable message at each total.
    panel = {(0, 0): (0,) * 8}
    counts = []
    for _ in range(11):
        new = {}
        for key, g in panel.items():
            for i in range(8):
                a = list(g)
                a[i] += 1
                new[added(key, (PAY[i], BIT[i]))] = tuple(a)
        panel = new
        counts.append(len(panel))
    assert counts == [8, 36, 118, 309, 660, 1152, 1638, 1943, 2056, 2078, 2080]
    print("Fixed-budget messages", counts, flush=True)
    # Only the four funding locations used in the archived drive changes.
    subset = {(0, 0)}
    for budget in range(1, 35):
        subset = {added(key, (PAY[i], BIT[i])) for key in subset for i in (0, 5, 6, 7)}
        if budget == 33:
            assert len(subset) == 2079
    assert len(subset) == 2080
    assert len({(29 * x + 4 * y) % 104 for x in range(4) for y in range(26)}) == 104
    return table, panel


def verify(table, panel):
    rows = loads(
        EX / "two_readings.json.gz",
        "30251170b43298fcbcd99198dc8603ec7d034cbc3ab37ac8ed466e6fff42b2b5",
    )
    control = loads(
        TIDE / "registration/sky/drives.json.gz",
        "ca4bda8fdc27a93df4b947952d74ed48e01a52a29d07ae732a393d43775070fc",
    )
    assert len(rows) == len(control) == 288
    outcomes = Counter()
    starts = set()
    for row, arms in zip(rows, control, strict=True):
        plus = row[2] == row[3]
        base = []
        for i, (early, finish) in enumerate(zip(row[7], arms[0], strict=True)):
            b = bytes.fromhex(early + finish)
            issues = [v for v in b if v < 3]
            assert issues and all(
                v == (issues[0] + j) % 3 for j, v in enumerate(issues)
            )
            base.append((issues[-1] + 1) % 3)
            # Net initial surplus, grants and opening adjustment for route via 3.
            supply = 600 * int(i in (0, 7)) + row[2] * ((i == 6) - (i == 5))
            supply += sum(n for u, _, n in row[6] if u == IDS[i])
            assert 2 * len(issues) - len(b) == supply
        start = tuple(base)
        assert table[number(start)] == start
        starts.add(start)
        for i, d in enumerate(DRIVE, 1):
            grant = [0] * 8
            grant[5 if plus == (d > 1) else 6] = abs(d - 1)
            predicted = table[added(number(start), pair_sum(grant))]
            paid = []
            for j, raw in enumerate(arms[i]):
                word = bytes.fromhex(raw)
                issues = [v for v in word if v < 3]
                assert all(v == (base[j] + n) % 3 for n, v in enumerate(issues))
                assert 2 * len(issues) - len(word) == grant[j]
                paid.append(len(issues))
                assert (base[j] + len(issues)) % 3 == predicted[j]
            assert advance(start, grant) == (predicted, tuple(paid))
            if d not in (103, 104):
                continue
            need = 1 + (2 - predicted[5]) % 3
            for sponsor in (0, 1):
                w = bytes.fromhex(arms[2 * i + 1 + sponsor][5])
                through = w[: w.index(2) + 1]
                assert len(through) == 2 * need
                assert sum(op < 3 for op in through) == need
                outcomes[d, plus, need] += 1
    assert outcomes == {
        (103, True, 1): 288,
        (103, False, 3): 288,
        (104, True, 1): 288,
        (104, False, 1): 288,
    }
    assert len(starts) == 2
    for h in starts:
        assert len({advance(h, g)[0] for g in panel.values()}) == 2080
    print("First payment to 3, local receipts at 10", dict(outcomes))


def initial_receipts(doors):
    # One service lane. Only 23 and 3 have surplus. Count first arrivals at 10.
    arrivals = [LINKS[4][doors[4]]]
    arrivals.extend(LINKS[6][(doors[6] + i) % 3] for i in range(3))
    return arrivals.count(5)


def may_read(table):
    assert IDS[5] == 10 and tuple(IDS[i] for i in (4, 6)) == (23, 3)
    assert set(LINKS[5]) == {4, 6, 8}
    assert all(5 in LINKS[k] for k in (4, 6))
    assert all(initial_receipts(h) == 1 + (h[4] == 1) for h in table.values())
    for width, count in ((1, 1280), (2, 2080)):
        assert len({
            tuple(tuple(row[(d + j) % 3] for j in range(width))
                  for row, d in zip(LINKS, h, strict=True))
            for h in table.values()
        }) == count
    assert 2**11 < len(table)


def translate(table, allowed, binary):
    """Partition the 2,080 original answers for each cumulative grant offset."""
    all_bits = (1 << 2080) - 1
    even = all_bits // 3
    masks = [0, 0, 0]
    for (a, b), doors in table.items():
        masks[(initial_receipts(doors) - 1) if binary else doors[5]] |= 1 << (2*a + b)
    if not binary:
        assert [m.bit_count() for m in masks] == [580, 534, 966]
    assert 966 > 3**6
    for i in range(8):
        assert max(Counter(h[i] for h in table.values()).values()) >= 736

    def shift(m, a, b):
        if b:
            m = ((m & even) << 1) | ((m >> 1) & even)
        return (m >> (2*a)) | ((m << (2080 - 2*a)) & all_bits)

    return [(key, tuple(shift(m, *key) for m in masks)) for key in allowed]


def choose(choices, group, binary):
    n = group.bit_count()
    best = (n+1, 0)
    found = None
    for key, (m0, m1, m2) in choices:
        a = (m0 & group).bit_count()
        b = (m1 & group).bit_count()
        c = n - a - b
        cost = max(a, b, c), -min(a, b, c)
        if cost < best or (not binary and cost == best and found and key < found[0]):
            best = cost
            found = key, (m0 & group, m1 & group, m2 & group)
        if (binary and abs(a - b) <= 1) or cost == ((n+2)//3, -(n//3)):
            break
    assert found and best[0] < n
    return found


def subtract(x, y):
    return added(x, (-y[0], -y[1]))

def questions(table, panel, binary=False):
    """Read at 10 alone, on one evolving copy. Track every legal serial path."""
    choices = translate(table, panel, binary)
    leaf = Counter()
    one = (0, 0, 0, 0, 1, 0, 3, 0) if binary else (0, 0, 0, 0, 0, 1, 0, 0)
    probe = pair_sum(one)

    def walk(group, records, offset, depth):
        assert group.bit_count() == len(records)
        if not records:
            return
        assert depth <= (12 if binary else 8)
        if len(records) == 1:
            (z, h), = records.items()
            reset = panel[subtract((0, 0), offset)]
            assert advance(h, reset)[0] == table[z]
            leaf[depth] += 1
            return
        key, parts = choose(choices, group, binary)
        control = panel[subtract(key, offset)]
        assert sum(control) == 11
        children = [{}, {}, {}]
        for z, h in records.items():
            prepared = advance(h, control)[0]
            assert prepared == table[added(z, key)]
            answer = initial_receipts(prepared) - 1 if binary else prepared[5]
            assert parts[answer] & (1 << (2*z[0]+z[1]))
            following, count = advance(prepared, one)
            assert count[5] and following == table[added(added(z, key), probe)]
            children[answer][z] = following
        for part, child in zip(parts, children, strict=True):
            walk(part, child, added(key, probe), depth + 1)

    walk((1 << 2080) - 1, table, (0, 0), 0)
    if binary:
        assert leaf == {10: 288, 11: 1152, 12: 640}
    else:
        assert leaf == {6: 13, 7: 1459, 8: 608}
    print("Questions at 10", dict(leaf))


def check():
    table, panel = alphabet()
    verify(table, panel)
    may_read(table)
    questions(table, panel)
    questions(table, panel, True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
