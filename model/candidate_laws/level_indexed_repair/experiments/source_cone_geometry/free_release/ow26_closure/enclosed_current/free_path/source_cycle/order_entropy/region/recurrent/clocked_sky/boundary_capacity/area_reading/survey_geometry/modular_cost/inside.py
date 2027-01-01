"""Last internal contacts under two measured flags at observer 33."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "mixture.py"))
B = M["B"]
NEW = run_path(str(HERE / "controls.py"))
SLICES = run_path(str(HERE.parents[1] / "common_receipts/read.py"))["slices"]
DIGEST = "e011527070772d83c10394d9dfb43c7450edca2e329f96bafa52a51926a1b7e6"
WALLETS = "847ba71824207291879afdfbe0f29990d0448c62dee7d1a4623f9550743d48a6"
LEAVES = (7, 65, 33)
# Next doors at 0, 7, 33, 65, before and after the positive change.
BEFORE = (("0112", "2112"), ("2112", "1112"), ("0220", "2220"), ("2220", "1220"))
AFTER = (("0112", "1112"), ("0220", "1220"), ("0110", "2212"), ("1120", "2222"))


def settings(pair):
    return tuple(tuple(map(int, digits)) for digits in pair)


def flags(panel, s):
    return tuple(
        panel["doors"][str(u)][(i - 1) % 3]
        for u, i in zip(panel["sites"], s, strict=True)
    )


def read(panel, book, plan):
    rows = list(B["W"]["G"]["routes"](panel, book))[6:]
    tapes = list(SLICES(book))[6:]
    assert len(rows) == len(tapes) == len(plan) and len(plan) in (432, 648)
    assert (
        book["collector"] == len(plan) + 6 and [path[0] for path, _, _ in rows] == plan
    )
    assert tuple((i + 1) % 3 for i in rows[-1][2]) == B["U"]
    marks = {}
    for i, (row, words) in enumerate(zip(rows, tapes, strict=True)):
        path, end, last = row
        if end[0] != 33:
            continue
        s = tuple((v + 1) % 3 for v in last)
        started = words[2][0] < 3
        assert started == (path[0] == 33)
        assert s[2] == end[1] + 1
        marks[i] = (started, s)
    assert 3 * len(marks) == len(plan)
    total = Counter(u for path, _, _ in rows for u in path)
    digits = ["".join(str((v + 1) % 3) for v in last) for _, _, last in rows]
    return marks, [end for _, end, _ in rows], total, digits


def census(panel, marks, weights):
    for c in (0, 1):
        sub = [(own, s) for own, s in marks.values() if s[2] == c + 1]
        assert len(sub) == 108
        assert Counter(s for own, s in sub if own) == {
            s: 3 for s in weights if s[2] == c + 1
        }
        # All three admitted last choices at 0, once per root-door pattern.
        for j in LEAVES:
            counts = Counter()
            for own, s in sub:
                v = flags(panel, s)
                sends = v[0] == j
                receives = v[panel["sites"].index(j)] == 0
                assert not (sends and receives)
                counts[own, 0 not in v[1:], int(sends) - int(receives)] += 1

            def table(test):
                return tuple(
                    sum(n for (a, b, t), n in counts.items() if test(a, b) and t == tag)
                    for tag in (1, -1, 0)
                )

            assert table(lambda a, b: a and b) == (12, 0, 24)
            assert table(lambda a, b: a) == ((27, 0, 36) if j == 33 else (18, 15, 30))
            assert table(lambda a, b: b) == ((24, 0, 24) if j == 33 else (12, 0, 36))
            assert table(lambda a, b: True) == (
                (72, 0, 36) if j == 33 else (18, 36, 54)
            )


def programs(panel, banks, plans, stops, widths, expected):
    assert len(plans) == len(banks) == 9
    marks, ends, total, doors = read(panel, banks[0], plans[0])
    for h, ((i, j), w, pair) in enumerate(zip(stops, widths, expected, strict=True)):
        u, v = settings(pair)
        for trial, start, x, y in ((1 + 2 * h, i, u, v), (2 + 2 * h, j, v, u)):
            assert Counter(plans[trial]) == Counter(plans[0])
            other, terminals, bill, altered = read(panel, banks[trial], plans[trial])
            assert total == bill
            assert doors[i - 1] == doors[j - 1] == altered[start - 1]
            assert doors[start + w - 1 :] == altered[start + w - 1 :]
            if expected == AFTER:
                assert doors[start - 1] == ("1220", "1112", "2102", "1112")[h]
            k = start + w // 2
            assert marks[k] == (True, x) and 0 not in flags(panel, x)[1:]
            assert other == {**marks, k: (True, y)} and 0 not in flags(panel, y)[1:]
            held = ends.copy()
            if expected == AFTER and h >= 2:
                held[k - 1], held[k + 1] = held[k + 1], held[k - 1]
                assert held != ends
            assert terminals == held
    return marks


def survey(panel, weights, prices):
    M["certify"](prices, weights)
    rotate = M["rotate"]
    by_class = defaultdict(list)
    for s in weights:
        v = tuple(prices[s, n] for n in M["R"])
        u = tuple(map(rotate, v))
        by_class[s[2], min(u, v, tuple(map(rotate, u)))].append(s)
    assert Counter(map(len, by_class.values())) == {1: 16, 2: 10, 3: 2}
    for (door, _), g in by_class.items():
        if len(g) == 2:
            assert {s[1] == s[2] for s in g} == {False, True}
        if len(g) == 3:
            assert sorted(g) == sorted(B["triple"](door - 1))
            assert all(s[1] == s[2] for s in g)
    for pair in BEFORE + AFTER:
        x, y = settings(pair)
        assert any(x in g and y in g for g in by_class.values())
        assert ((x[1] == x[2]) != (y[1] == y[2])) == (pair in AFTER[2:])
    for c in (0, 1):
        assert [flags(panel, t)[0] for t in B["triple"](c)] == [65, 7, 33]

    # For every original setting, B at each section depends only on the inside bit.
    # The four rows give (B when not sent there, B when sent there).
    for n, clock in ((6, ((527, 480), (431, 384))), (15, ((2879, 2760), (3119, 3000)))):
        for pair in BEFORE + AFTER:
            x, y = settings(pair)
            for s in (x, y):
                outside, inside = clock[s[2] - 1]
                if pair == AFTER[2] and n == 15:
                    outside, inside = clock[1]
                v = prices[s, n]
                for j in LEAVES:
                    assert B["area"](v) == (
                        inside if flags(panel, s)[0] == j else outside
                    )
                    v = rotate(v)

    def block_area(s, r, k):
        v = tuple(x + k * y for x, y in zip(prices[s, r], prices[s, 18], strict=True))
        return B["area"](v)

    for r in M["R"]:
        # For each clock use affine differences L-H and L-M, values at k=0,1.
        checks = []
        for c in range(2):
            t = B["triple"](c)
            vals = [[block_area(s, r, k) for s in t] for k in (0, 1)]
            checks.append([(x - z, x - y) for x, y, z in vals])
        if r in (6, 15):
            base = []
            for k in range(2):
                assert (
                    checks[0][k]
                    == checks[1][k]
                    == (0, (47 if r == 6 else 119) + 144 * k)
                )
                base.append(
                    block_area(B["triple"](0)[0], r, k)
                    - block_area(B["triple"](1)[0], r, k)
                )
            assert base == ([96, 384] if r == 6 else [-240, -528])
        else:
            assert any(
                (a > 0 and b >= a) or (a < 0 and b <= a) or (v <= u <= 0)
                for (a, u), (b, v) in checks
            )


def main():
    raw = decompress((HERE / "budgets.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == B["DIGEST"]
    old, purchases = json.loads(raw)
    panel = B["Q"]["census"]()[0]
    assert panel["sites"] == [0, 7, 33, 65]
    weights = B["registered"](panel, old)
    prices = B["surveys"](panel, purchases)
    plans, stops = B["plans"]()
    base = programs(panel, old, plans, stops, (3,) * 4, BEFORE)
    census(panel, base, weights)
    raw = decompress((HERE / "controls.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    plans = NEW["plans"]()
    assert (
        sha256(json.dumps(plans, separators=(",", ":")).encode()).hexdigest() == WALLETS
    )
    fresh = programs(panel, json.loads(raw), plans, NEW["STOPS"], NEW["WIDTHS"], AFTER)
    census(panel, fresh, weights)
    assert Counter(fresh.values()) == Counter(base.values())
    survey(panel, weights, prices)
    # Display values only. Strict comparisons use the integer squared areas above.
    p, q = [(sqrt(hi) - sqrt(lo)) / 144 for hi, lo in ((527, 480), (431, 384))]
    r, s = [(sqrt(hi) - sqrt(lo)) / 360 for hi, lo in ((2879, 2760), (3119, 3000))]
    f = (r - s) / (r - s + q - p)
    gain = log(2) / (f * p + (1 - f) * r)
    print("Area fraction at 6, gain, missed slope on the short outlet-0 test")
    print(f, gain, gain * (1 - f) * (r - s) / 108)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit(
            "Enable assertions. Use --acquire to repeat the new comparisons."
        )
    if sys.argv[1:]:
        data = json.dumps(
            NEW["acquire"](), sort_keys=True, separators=(",", ":")
        ).encode()
        assert sha256(data).hexdigest() == DIGEST
    main()
