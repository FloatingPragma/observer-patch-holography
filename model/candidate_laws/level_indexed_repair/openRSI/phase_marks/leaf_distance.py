"""Blind discrimination of a unit at 10 using the two remote signed exits."""

from collections import Counter
from functools import lru_cache
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
METER = run_path(str(HERE / "balance_meter.py"))
D = run_path(str(HERE / "doors.py"))
IDS = D["IDS"]
CENTRE = (3, 10, 21, 38)
DEFER = (6, 19, 22, 26, 30, 34, 45, 50, 62, 65, 73, 77, 88, 92, 97)
PROGRAMS = ((10,) * 7, (19, 10, 3, 40, 10, 3))
# Actions indexed solely by successive cumulative sums of the two exits.
POLICY = {
    (): 40,
    (0,): 19,
    (0, 1): 21,
    (0, 1, 1): 3,
    (0, 0): 19,
    (0, 0, 1): 38,
    (0, -1): 19,
    (-1,): 40,
    (-1, 0): 23,
    (-1, 0, 0): 10,
    (-1, -1): 38,
    (-1, -1, -1): 10,
    (1,): 19,
    (1, 1): 19,
    (1, 1, 2): 21,
    (1, 0): 19,
    (1, 0, 0): 23,
    (1, 2): 8,
    (1, 2, 2): 23,
}


def signal(seq):
    def one(word):
        b = bytes.fromhex(word)
        return b.count(0) - b.count(1)

    return one(seq[0]), one(seq[7])


add = D["added"]
SHIFT = {u: (D["PAY"][i], D["BIT"][i]) for i, u in enumerate(IDS)}
START = (640, 1)
ZERO = (0, 0)


def location(d):
    return add(START, D["pair_sum"]((0, 0, 0, 0, 0, 103 - d, 0, 0)))


def reader(table):
    @lru_cache(None)
    def counts(h, u):
        g = tuple(int(v == u) for v in IDS)
        hands, issues = D["advance"](table[h], g)
        h2 = add(h, SHIFT[u])
        assert hands == table[h2]
        return h2, issues[7] - g[7]

    return counts


def receipt_codes(table, counts):
    """Build the entire codebook before opening the new records."""
    initial, decode = {}, {}
    for d in range(101):
        h = location(d)
        hands, issues = D["advance"](table[START], (0, 0, 0, 0, 0, 103 - d, 0, 0))
        assert table[h] == hands
        initial[d] = issues[7]
        word = [initial[d]]
        for _ in range(5):
            h, r = counts(h, 23)
            word.append(r)
        assert tuple(word) not in decode
        decode[tuple(word)] = d
    assert decode[21, 0, 1, 0, 1, 1] == 4 and decode[21, 0, 1, 0, 1, 0] == 5
    assert decode[22, 0, 1, 0, 1, 0] == 0 and decode[14, 1, 0, 0, 1, 1] == 37
    return initial, decode


def count_limits(initial, counts):
    groups = {}
    for d, n in initial.items():
        groups.setdefault(n, []).append(location(d))
    root = tuple(tuple(g) for g in groups.values() if len(g) > 1)

    @lru_cache(None)
    def parts(group, u, binary=False):
        cells = {}
        for h in group:
            p, n = counts(h, u)
            cells.setdefault(bool(n) if binary else n, []).append(p)
        return tuple(tuple(c) for c in cells.values() if len(c) > 1)

    def fixed(groups, n, binary=False):
        if not groups:
            return True
        if not n:
            return False
        return any(
            fixed(tuple(p for g in groups for p in parts(g, u, binary)), n - 1, binary)
            for u in IDS
        )

    @lru_cache(None)
    def adaptive(g, n, sites, binary=False):
        return n > 0 and any(
            all(adaptive(p, n - 1, sites, binary) for p in parts(g, u, binary))
            for u in sites
        )

    assert len(groups) == 22 and len(root) == 20
    assert not fixed(root, 4) and not fixed(root, 5, True)
    outside = tuple(u for u in IDS if u != 10)
    for sites, n, failures, presence_only in (
        (IDS, 3, 5, False),
        (CENTRE, 5, 4, False),
        (outside, 4, 1, False),
        (IDS, 3, 8, True),
        (outside, 5, 1, True),
    ):
        assert sum(not adaptive(g, n, sites, presence_only) for g in root) == failures
        assert all(adaptive(g, n + 1, sites, presence_only) for g in root)
    print("40 alone, keeping the initial count. Fixed 5. Feedback 4, or 5 outside 10.")


def landed(s):
    return sum(b >= 3 for b in bytes.fromhex(s))


def check_stops(table, initial, decode, probes, saved, key, trials):
    """Reduce every certified cut to the resulting clearance report."""
    t = METER["T"]
    panel = t["load"](t["EX"] / "two_readings.json.gz", t["PANEL"])
    (early,) = [r[7] for r in panel if r[:6] == key]
    ref = saved[tuple(key)]
    start = [a + b for a, b in zip(early, ref[0], strict=True)]
    hands = tuple(
        (next(v for v in reversed(bytes.fromhex(s)) if v < 3) + 1) % 3 for s in start
    )
    assert hands == table[START]
    cap = METER["capacities"](t["decode"](key, ref[3]))
    pending = {(d, j) for j, n in cap.items() for d in range(n + 1)}
    seven, marks, first = {}, set(), {}
    assert [d for d, _ in probes] == list(range(101))
    words = {d: tuple(landed(s[7]) for s in steps) for d, steps in probes}
    for d, j, p, x, y in trials:
        pending.remove((d, j))
        if j == 3:
            first[d] = y
        paid = [w[: 2 * k] + v for w, k, v in zip(ref[3], p, x, strict=True)]
        assert landed(paid[7]) == initial[d]
        report = []
        for s, h in zip(paid, hands, strict=True):
            issues = [v for v in bytes.fromhex(s) if v < 3]
            assert all(v == (h + i) % 3 for i, v in enumerate(issues))
            report.append((h + len(issues)) % 3)
        assert tuple(report) == table[location(d)]
        answer = decode[(landed(paid[7]),) + words[d]]
        receipt, probe = t["decode"](key, x), t["decode"](key, y)
        local = METER["balance"](receipt[3], receipt[23], probe[3])
        assert answer == d and 1 + cap[j] - answer == local
        prior = (j, tuple(p), tuple(x[:5] + x[6:]))
        seven.setdefault(prior, []).append((d, 10 in probe[3], signal(y)))
    assert not pending and len(first) == 101
    assert Counter(map(len, seven.values())) == {1: 1709, 2: 338}
    for (j, _, _), g in seven.items():
        if len(g) == 2:
            (a, yes, high), (b, no, low) = sorted(g)
            assert b == a + 1 and yes and not no and high == low == ZERO
            marks.add((j, b))
    assert {d for _, d in marks} == {d for j, d in marks if j == 3} == set(DEFER)
    return first


def presence(probes, control, decode):
    bits = {}
    for w, d in decode.items():
        answer = (w[0], *map(bool, w[1:]))
        bits.setdefault(answer, []).append(d)
    assert [a for a in bits.values() if len(a) > 1] == [[82, 83]]
    assert [d for d, _ in control] == [82, 83]
    for d, steps in control:
        assert len(steps) == 6 and steps[:5] == probes[d][1]
        assert tuple(landed(s[7]) for s in steps) == (0, 1, 0, 0, 84 - d, d - 82)
        assert decode[(5, 0, 1, 0, 0, 84 - d)] == d
    # A shorter test when only the thirty paired preparations are offered.
    lookup = {}
    for w, d in decode.items():
        if d in MENU:
            lookup[(w[0] % 8, *map(bool, w[1:5]))] = d
    assert len(lookup) == 30


MENU = tuple(v for d in DEFER for v in (d, d - 1))
HALVES = tuple(tuple(location(d) for d in MENU[i::2]) for i in (0, 1))


def predict(table):
    @lru_cache(None)
    def response(h, q):
        a, b = table[h], table[add(h, q)]
        return tuple(int(b[i] == 1) - int(a[i] == 1) for i in (0, 7))

    return response


def pair(z):
    return z


def difference(z):
    return z[0] - z[1]


def limits(response, sites, channel, length, adaptive, remaining):
    """Eliminate every shorter fixed word and solve the feedback game."""

    @lru_cache(None)
    def same(q):
        left, right = [[channel(response(h, q)) for h in part] for part in HALVES]
        return sum(
            (x == y) << (15 * i + j)
            for i, x in enumerate(left)
            for j, y in enumerate(right)
        )

    def best(q, mask, n):
        if not n:
            return mask.bit_count()
        return min(
            best(p, mask & same(p), n - 1) for p in (add(q, SHIFT[u]) for u in sites)
        )

    @lru_cache(None)
    def win(a, b, q, n):
        if not a or not b:
            return True
        if n == 0:
            return False
        for u in sites:
            p = add(q, SHIFT[u])
            cells = {}
            for j, group in enumerate((a, b)):
                for h in group:
                    cells.setdefault(channel(response(h, p)), [[], []])[j].append(h)
            if all(
                win(tuple(lows), tuple(highs), p, n - 1)
                for lows, highs in cells.values()
            ):
                return True
        return False

    left = best(ZERO, (1 << 225) - 1, length - 1)
    if remaining is not None:
        assert left == remaining
    assert left > 0
    assert not win(*HALVES, ZERO, adaptive - 1) and win(*HALVES, ZERO, adaptive)
    print(
        len(sites),
        channel.__name__,
        "fixed",
        length,
        "feedback",
        adaptive,
        "one short",
        left,
    )


def dictionary(response, channel, program=None):
    lookup, internal = {}, set()
    for bit, group in enumerate(HALVES):
        for h in group:
            q, word = ZERO, ()
            while True:
                if program is None:
                    if word not in POLICY:
                        break
                    internal.add(word)
                    u = POLICY[word]
                else:
                    if len(word) == len(program):
                        break
                    u = program[len(word)]
                q = add(q, SHIFT[u])
                word += (channel(response(h, q)),)
            assert bit == lookup.setdefault(word, bit)
    if program is None:
        assert set(POLICY) == internal and len(lookup) == 20
    return lookup


def forecasts(response):
    books = {}
    for channel, program in (
        (pair, PROGRAMS[0]),
        (sum, (3, 10, 3, 10, 21, 10, 10, 10, 10)),
        (difference, (3, 10, 21, 3, 10, 10, 10, 10, 10)),
    ):
        length = len(program)
        limits(
            response,
            CENTRE,
            channel,
            length,
            min(length, 8),
            2 if length == 9 else None,
        )
        limits(response, IDS, channel, 6, 4, 1 if channel == pair else None)
        books[channel, 0] = dictionary(response, channel, program)
        books[channel, 1] = dictionary(response, channel, PROGRAMS[1])
    books[sum, 2] = dictionary(response, sum)
    return books


def measured(steps, feedback):
    x = y = 0
    reports = []
    for u, seq in steps:
        if feedback:
            assert POLICY[tuple(map(sum, reports))] == u
        a, b = signal(seq)
        x += a
        y += b
        reports.append((x, y))
    if feedback:
        assert tuple(map(sum, reports)) not in POLICY
    return reports


def check_signed(books, response, first, fixed, feedback):
    assert [d for d, *_ in fixed] == [d for d, _ in feedback] == list(MENU)
    assert Counter(len(w) for _, w in feedback) == {3: 7, 4: 23}
    for idx, ((d, a, b), (_, steps)) in enumerate(zip(fixed, feedback, strict=True)):
        assert first[d] == a[0]
        for i, trial in enumerate(
            (
                list(zip(PROGRAMS[0], a, strict=True)),
                list(zip(PROGRAMS[1], b, strict=True)),
                steps,
            )
        ):
            readings = measured(trial, i == 2)
            for f in ((pair,), (pair, sum, difference), (sum,))[i]:
                bit = books[f, i][tuple(map(f, readings))]
                assert bit == idx % 2
            q = ZERO
            for z, (u, _) in zip(readings, trial, strict=True):
                q = add(q, SHIFT[u])
                assert response(location(d), q) == z
    actions = dict(feedback)
    for pos, d in ((0, 22), (7, 6)):

        def view(v):
            return [(u, seq[pos]) for u, seq in actions[v]]

        assert view(d) == view(d - 1)


def check():
    assert IDS == METER["IDS"] == (19, 8, 21, 38, 23, 10, 3, 40)
    assert all(D["LINKS"][i][:2] == (8, 8) for i in (0, 7))
    table, _ = D["alphabet"]()
    counts = reader(table)
    initial, decode = receipt_codes(table, counts)
    count_limits(initial, counts)
    response = predict(table)
    books = forecasts(response)
    saved = METER["histories"]()
    load = METER["T"]["load"]
    data = [
        load(HERE / "all_balances.json.gz", METER["ALL"]),
        load(
            HERE / "count_replies.json.gz",
            "a5bffbb53c8b652c0252df4525ca7564b430828fceba981197cfb01327414012",
        ),
        load(
            HERE / "presence_replies.json.gz",
            "a02ea050b3e5d40208f74b369c9b2d01caf8db1c145d1ace305b40aab4714a27",
        ),
        load(
            HERE / "distance_replies.json.gz",
            "6933e97ab9b7e4f1490c1fc943f62961c55adaba13616b8fcfa44c5d7000b2cb",
        ),
        load(
            HERE / "feedback_replies.json.gz",
            "e933c8d71622c282a6515e2f665ef0387109386e5bdc59f60515289fc0efc1ce",
        ),
    ]
    for column in data:
        assert [r[0] for r in column] == [
            [pr, 0, 0, 0, 113, 118] for pr in (False, True)
        ]
    for batch in zip(*data, strict=True):
        key = batch[0][0]
        stops, probes, control, fixed, feedback = [r[1] for r in batch]
        first = check_stops(table, initial, decode, probes, saved, key, stops)
        presence(probes, control, decode)
        check_signed(books, response, first, fixed, feedback)
        print(
            key,
            "40 identified all 101 deficits. Relay agreement at",
            len(stops),
            "cuts and balances.",
        )
        print(
            "Both fixed plans and the adaptive sum decoded",
            len(feedback),
            "paired preparations.",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
