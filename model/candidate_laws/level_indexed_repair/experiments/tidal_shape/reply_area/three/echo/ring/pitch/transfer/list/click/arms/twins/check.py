"""Cross-check registered reports, first sales and the clock on both sponsors."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import product, combinations, groupby
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "protocol.py"))
E, P, IDS, PAIR, FIRST = (T[k] for k in ("E", "P", "IDS", "PAIR", "FIRST"))
FILL = ((), (21,), (38,), PAIR)
SHA = "b172a890c101769751229deb98cee34a7f6712964b611082c0bc8d8bf9fa2e87"


def load():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    return json.loads(raw)


def pattern(m, i, start=40):
    locations = [(row[0] - row[i] + 1) // 3 for row in m]
    assert len(set(locations)) == len(locations)
    word = "".join(str(int(j in locations)) for j in range(start + 1, start + 21))
    assert word == word[:4] * 5 and word[:4].count("1") == 2
    return word[:4]


def stamps(books, front):
    h = [
        (pos, k + 1, front[1][k])
        for k, pos in enumerate(j for j, x in enumerate(books[0]) if x >= 3)
    ]
    z = [
        (pos, front[0][k], k + 1)
        for k, pos in enumerate(j for j, x in enumerate(books[7]) if x >= 3)
    ]
    return h, z


def answers(h, z, start):
    trips = tuple(sorted(r[-1] for r in E["trip"](h, z, start)))
    assert len(trips) == 2
    return pattern(h, 1, start), pattern(z, 2, start), trips


def cost(books, pair):
    return tuple(
        next(i for i, x in enumerate(books[IDS.index(v)]) if x < 3) for v in pair
    )


def period(w):
    return 2 if w[:2] == w[2:] else 4


def simulate(
    hand, pair, fill, mark, pr, turns=T["TURNS"], first=40, relay=23, payer=40, grant=1
):
    """From cleared opening to signed words. A probe uses its relay’s local receipt count."""
    doors = list(hand)
    units = [
        int(u not in pair or u in fill) + T["BUDGET"] * int(u in (19, 40)) for u in IDS
    ]
    words = [bytearray() for u in IDS]
    slots = P["slots"](pr)
    count = 0
    probe = None
    for half in range(2 * turns):
        pending = defaultdict(list)
        for i, u in enumerate(IDS):
            if u % 2 != (half + first) % 2:
                continue
            for _ in range(min(3, units[i] - 1)):
                d = doors[i]
                v = P["NEAR"][i][d]
                words[i].append(d)
                units[i] -= 1
                doors[i] = (d + 1) % 3
                if v != 42:
                    pending[v].append(u)
        for v, who in pending.items():
            i = IDS.index(v)
            words[i].extend(sorted(3 + slots[v].index(u) for u in who))
            units[i] += len(who)
            if v == relay and payer in who:
                count += 1
                if count == mark:
                    units[i] += grant
                    probe = len(words[i])
    return tuple(map(bytes, words)), probe


def prefix(b, front, qty=3, peer=True):
    def cut(i):
        end = [k for k, x in enumerate(b[i]) if x >= 3][qty - 1] + 1
        return b[i][:end]

    return (
        cut(0),
        cut(7),
        tuple(front[1][:qty]),
        tuple(front[0][:qty]),
        cut(5) if peer else b"",
    )


def reports(pr, b):
    h, z = E["propagate"](pr, b)
    return [[q[1] for q in z], [q[2] for q in h]]


def calibrator(pr):
    # Generate from the known graph, with no stored outcomes in the inverse.
    result = {}
    short = set()
    for hand in T["openings"]():
        b, _ = simulate(hand, PAIR, (21,), 0, pr, 20)
        front = reports(pr, b)
        result[prefix(b, front)] = hand
        short.add(prefix(b, front, 2))
    assert len(result) == 81 > len(short)
    return result


def calibration():
    tables = [calibrator(p) for p in (False, True)]
    out = {}
    for pr, hand, pair, fill, mark, bills, grant, raw, front in load():
        if (
            tuple(pair) != PAIR
            or fill != [21]
            or mark
            or hand[0] != FIRST[0]
            or hand[7] != FIRST[7]
        ):
            continue
        b = tuple(bytes.fromhex(w) for w in raw)
        inferred = tables[pr][prefix(b, front)]
        assert inferred == tuple(hand)
        out[pr, inferred] = inferred
    assert len(out) == 162
    return out


def donation(hand):
    # Only 21 issues twice, first to the collector and then to vacant 38.
    assert hand[2] == 0 and P["NEAR"][2][:2] == (42, 38)
    return (*hand[:2], 2, *hand[3:])


def predict():
    panel = {}
    for pr, hand in calibration():
        b, _ = simulate(donation(hand), PAIR, PAIR, 0, pr)
        r = reports(pr, b)
        panel[pr, hand] = b, r
    return panel


def digest(panel):
    return sha256(
        json.dumps(
            [
                [p, h, [x.hex() for x in b], r]
                for (p, h), (b, r) in sorted(panel.items())
            ],
            separators=(",", ":"),
        ).encode()
    ).hexdigest()


FORECAST = "6ddbc9281022d8f2d2c81d63ebe9f02e6afb29f930e168530ab1af85b4912bb8"
SALE = "9a11d95b3ef015d5f965db12afe111080bf92bb548ad245a40b07c66c5dd8bd2"
ORIGINAL = [
    ("1001", "0101", (7, 8)),
    ("1010", "0110", (8, 10)),
    ("1010", "0110", (8, 10)),
    ("1010", "1010", (8, 10)),
]


def position(pr, book, start):
    # After intake start, score 16 overlapping pairs. Source identities are
    # used for the separate phase check only.
    slots = P["slots"](pr)[23]
    cash, left, right = (3 + slots.index(u) for u in (40, 38, 10))
    it = iter(groupby(book, lambda x: x >= 3))
    marks = []
    for income, x in it:
        assert income
        x = list(x)
        assert x.count(cash) == 1
        out, y = next(it)
        assert not out
        marks.append((x.count(left), x.count(right), len(tuple(y))))
    part = marks[start : start + 20]
    assert len(part) == 20 and part == part[:4] * 5
    a, b, jobs = zip(*part, strict=True)
    assert sum(a[:4]) == sum(b[:4]) == 1
    return (b.index(1) - a.index(1)) % 4, sum(
        x + y >= 4 for x, y in zip(jobs[:16], jobs[1:17], strict=True)
    )


def contrast(word, blank):
    diff = tuple(int(x) - int(y) for x, y in zip(word, blank, strict=True))
    # One is the null signal here. All nonzero differences have zero mean.
    return next(k for k in (1, 2, 4) if diff == diff[k:] + diff[:k])


def tests():
    observed = {}
    for pr, hand, pair, fill, mark, bills, g, raw, front in load():
        key = (pr, tuple(hand), tuple(pair), tuple(fill), mark)
        assert key not in observed
        books = tuple(bytes.fromhex(w) for w in raw)
        assert (books, g) == simulate(*key[1:], pr)
        assert front == reports(pr, books)
        if tuple(pair) == PAIR:
            for bill, order in zip(bills, (pair, pair[::-1]), strict=True):
                assert bill == [
                    [u, 2 - int(u in fill), FIRST[IDS.index(u)]] for u in order
                ]
        else:
            assert not bills
        h, z = stamps(books, front)
        original = answers(h, z, 40)
        after = answers(h, z, 104)
        if not mark:
            assert original == after
        observed[key] = (original, after, books, front)
    assert set(observed) == {
        (pr, *spec) for pr in (False, True) for spec in T["cases"]()
    }
    for pr in (False, True):

        def read(hand=FIRST, mark=0):
            return [observed[pr, hand, PAIR, f, mark] for f in FILL]

        for hand in ((i, *FIRST[1:7], j) for i, j in product(range(3), repeat=2)):
            base = read(hand)
            assert [r[0] for r in base] == ORIGINAL
            assert [sum(cost(r[2], PAIR)) for r in base] == [4, 3, 3, 2]
            x, y = base[1:3]
            assert x[3] == y[3] and [
                u
                for u, left, right in zip(IDS, x[2], y[2], strict=True)
                if left != right
            ] == [21, 38]
            for mark in range(64, 68):
                a, b = read(hand, mark)[1:3]
                assert a[0] == b[0] == ORIGINAL[1]
                assert a[1] == ("1010", "1100", (6, 6)) and b[1] == (
                    "1010",
                    "1100",
                    (8, 10),
                )
                for j in (0, 7):
                    assert a[2][j] == b[2][j]
                assert a[3][1][:34] == b[3][1][:34] and [a[3][1][34], b[3][1][34]] == [
                    34,
                    33,
                ]
                assert position(pr, a[2][4], 40) == position(pr, b[2][4], 40) == (0, 8)
                assert position(pr, a[2][4], 104) == (3, 4) and position(
                    pr, b[2][4], 104
                ) == (0, 8)
        good = []
        specific = []
        joint = Counter()
        for pair in combinations(IDS[1:7], 2):
            r = [observed[pr, FIRST, pair, f, 0][0] for f in (pair[:1], pair[1:], pair)]
            if tuple(period(y[1]) for y in r) == (4, 4, 2):
                good.append(pair)
            blank = observed[pr, FIRST, pair, (), 0][0][1]
            if tuple(contrast(y[1], blank) for y in r) == (4, 4, 2):
                specific.append(pair)
        assert len(good) == 6 and specific == [PAIR]
        for hand in T["openings"]():
            cases = read(hand)
            sig = tuple(period(q[0][1]) for q in cases[1:])
            jobs = tuple(sum(cost(q[2], PAIR)) for q in cases)
            joint[sig, jobs] += 1
        assert sum(n for (s, j), n in joint.items() if s == (4, 4, 2)) == 8
        assert sum(n for (s, j), n in joint.items() if j == (4, 3, 3, 2)) == 54
        assert joint[(4, 4, 2), (4, 3, 3, 2)] == 8
    print(
        len(observed),
        "native trials. Occupied 21 after the late pulse gave (6,6), missing the initial (10,12) forecast.",
    )
    return observed


def sales():
    raw = decompress((HERE / "sales.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SALE
    return json.loads(raw)


def quote(hand, fill, order, pr, pair=PAIR):
    # Demand the next issue. Supply a single grant after each denial.
    stock = dict.fromkeys(IDS, 1)
    for u in pair:
        stock[u] = int(u in fill)
    index = dict(zip(IDS, hand, strict=True))
    logs = defaultdict(bytearray)
    amounts = []
    for u in order:
        n = 0
        while stock[u] <= 1:
            stock[u] += 1
            n += 1
        amounts.append(n)
        stock[u] -= 1
        i = index[u]
        logs[str(u)].append(i)
        index[u] = (i + 1) % 3
        v = P["NEAR"][IDS.index(u)][i]
        if v != 42:
            stock[v] += 1
            logs[str(v)].append(3 + P["slots"](pr)[v].index(u))
    return [amounts, {u: b.hex() for u, b in logs.items()}], tuple(stock.values())


def held(observed):
    forecast = predict()
    assert digest(forecast) == FORECAST
    got = {}
    matched = {}
    summary = Counter()
    relative = Counter()
    for pr, hand, bills, first, raw, r, lane in sales():
        h = tuple(hand)
        key = pr, h
        assert key not in got and not lane
        assert first == [
            "",
            "",
            "0001",
            bytes([3 + P["slots"](pr)[38].index(21)]).hex(),
            "",
            "",
            "",
            "",
        ]
        assert all(x.startswith(y) for x, y in zip(raw, first, strict=True))
        words = tuple(
            bytes.fromhex(x[len(y) :]) for x, y in zip(raw, first, strict=True)
        )
        assert (words, r) == forecast[key]
        got[key] = words, r
        after = answers(*stamps(words, r), 40)
        prior = [observed[pr, h, PAIR, f, 0][0] for f in FILL[1:]]
        signature = tuple(period(y[1]) for y in prior)
        summary[pr, signature, period(after[1])] += 1
        blank = observed[pr, h, PAIR, (), 0][0][1]
        relative[pr, tuple(contrast(y[1], blank) for y in prior + [after])] += 1
        if hand == list(FIRST):
            assert after == ("0011", "1010", (7, 8))
        for i, (fill, trial) in enumerate(zip((*FILL, PAIR), bills, strict=True)):
            H = h if i < 4 else donation(h)
            prices = []
            for order, (pos, record) in enumerate(
                zip(combinations(range(6), 3), trial, strict=True)
            ):
                script = [21 if j in pos else 38 for j in range(6)]
                target, stock = quote(H, fill, script, pr)
                assert record == target
                price = sum(record[0])
                prices.append(price)
                if order in (0, 19):
                    assert price == 7 - len(fill)
                    assert matched.setdefault(order, stock) == stock
            assert Counter(prices) == (
                Counter({7 - len(fill): 14, 6 - len(fill): 6})
                if i < 4
                else Counter({5: 20})
            )
    assert got.keys() == forecast.keys() and digest(got) == FORECAST
    for pr in (False, True):
        assert relative[pr, (4, 4, 2, 2)] == 6
        assert (
            sum(n for (p, s), n in relative.items() if p == pr and s[:3] == (4, 4, 2))
            == 7
        )
        assert summary[pr, (4, 4, 2), 2] == 6 and summary[pr, (4, 4, 2), 4] == 2
        assert sum(n for (q, s, b), n in summary.items() if q == pr and s[-1] != b) == 7
    for pr in (False, True):
        buckets = defaultdict(set)
        detailed = defaultdict(set)
        for h in T["openings"]():
            _, _, b, r = observed[pr, h, PAIR, (21,), 0]
            sig = (b[0], b[7], tuple(r[0]), tuple(r[1]))
            full, front = got[pr, h]
            buckets[sig].add((full[0], full[7], tuple(front[0]), tuple(front[1])))
            detailed[sig].add(full)
        assert len(buckets) == 70 and sum(len(x) > 1 for x in buckets.values()) == 1
        assert sum(len(x) > 1 for x in detailed.values()) == 11
    print(
        len(got),
        "withheld preparations, both report lists and eight books per run. Forecast digest",
        digest(got),
    )
    print(
        "Price checks",
        len(got) * 5 * 20,
        "different frequencies with equal double bills",
        sum(n for (q, s, b), n in summary.items() if s[-1] != b),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    held(tests())
