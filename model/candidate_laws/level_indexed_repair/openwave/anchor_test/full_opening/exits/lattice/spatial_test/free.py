"""The same test, a purchase and one free flight. See FREE.md."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "measured_meter.py"))
P, T = M["P"], M["T"]
D = P["D"]
B = P["B"]
V = range(38)
BLOCKS = M["M"]["BLOCKS"]
ORDERS = BLOCKS + (BLOCKS[5][::-1],)
FILE = HERE / "free.json.gz"
RAW = "85dbcc00a7166ff81a6e64920d2b5cbe7a0eb1dadcedab608311b28c6dd983e3"
PLAN = "b4bff2ae56478485ec241c0d4f791ac386b2a699a6d153a871cc1c747903fcf3"
FIT = "d6385ae1a49091a6bcbe1709776a2038c01e171e3206648f4b71ad81a7c9c7f4"
CONTROLS = ((), (2, 12), (13, 34))
# Complete turns of a balanced purchase including each possible bid and the probe.
SUPPORT = [
    7,
    8,
    8,
    7,
    8,
    7,
    7,
    8,
    7,
    7,
    8,
    7,
    7,
    7,
    7,
    7,
    7,
    7,
    7,
    7,
    7,
    6,
    6,
    6,
    6,
    6,
    6,
    6,
    6,
    6,
    6,
    6,
    4,
    5,
    4,
    4,
    4,
    4,
]


def check_inputs():
    assert sha256((HERE / "FREE_PLAN.md").read_bytes()).hexdigest() == PLAN
    raw = (HERE / "free_times.json").read_bytes()
    assert sha256(raw).hexdigest() == FIT
    return json.loads(raw)


def restore(bids):
    z = [a + b for a, b in zip(SUPPORT, T["Z"], strict=True)]
    grants = Counter({u: 3 * z[u] - sum(z[v] for v in D[u] if v < 38) for u in V})
    assert grants.total() == 37
    grants.subtract([*bids, 26])
    assert min(grants.values()) >= 0
    return list(grants.elements())


def flight(h):
    h = list(h)
    w = [8]
    while w[-1] != 38:
        u = w[-1]
        w.append(D[u][h[u]])
        h[u] = (h[u] + 1) % 3
    return w


def menu():
    start = P["opening"]()[0]
    stats = Counter()
    selected = {}
    for p in M["ALL"]:
        h = B["prepare"](start, p)
        if flight(h).count(8) >= 7:
            n = B["bounded"](h)
            stats[n] += 1
            if n < 2:
                selected[p] = B["bid"](h, 1)
        if p in CONTROLS:
            selected[p] = P["minimum"](h)
    assert stats == {0: 145, 1: 115, 2: 61, 3: 35}
    return selected


def acquire():
    check_inputs()
    tools = run_path(str(HERE / "acquire_price.py"))
    lab, a = tools["L"], tools["A"]
    panel = menu()
    result = []
    for flip in (False, True):
        base = lab["Settlement"](
            lab["prepare"](0, placement=1, stock=4, seed=1744, reverse_priority=flip)
        ).advance()

        def pay(bank, batch):
            lab["advance_reserved"](bank, batch)
            assert bank.settled

        rows = []
        for i, (p, bids) in enumerate(panel.items()):
            funds = list(p) + list(M["METER"])
            for offer in ((), bids):
                funds += list(offer) + [26] + restore(offer)
            b = lab["reserve"](base, funds)
            for u in p:
                pay(b, [u])
            mark = a["cut"](b)[11]
            for u in M["METER"]:
                pay(b, [u])
            word = b.words(11)[mark:].tobytes().hex()
            jobs = []
            for offer in ((), bids):
                before = a["cut"](b)
                for u in offer:
                    pay(b, [u])
                paid = a["since"](b, before)
                cut = a["cut"](b)
                pay(b, [26])
                jobs.append([paid, a["since"](b, cut)])
                pay(b, restore(offer))
            assert not b.remaining
            arms = []
            for setting in ORDERS:
                # Each continuation has actually performed both purchases.
                c = lab["reserve"](b, list(setting) + [8])
                before = a["cut"](c)
                for u in setting:
                    pay(c, [u])
                history = a["since"](c, before)
                cut = a["cut"](c)
                pay(c, [8])
                assert not c.remaining
                moves = a["since"](c, cut)
                # Independent follow-up, after collection. No grant occurs in flight.
                later = lab["reserve"](c, [26])
                pay(later, [26])
                arms.append([history, moves, a["since"](later, a["cut"](c))])
            rows.append([p, word, bids, jobs, arms])
            if i % 80 == 0:
                print(flip, i, flush=True)
        result.append([flip, a["since"](base, [0] * 38), rows])
    return json.dumps(result, sort_keys=True, separators=(",", ":")).encode()


def on_book(h, slots, grants):
    """One excess unit at a time, including the terminal issue."""
    state = list(h)
    books = [bytearray() for _ in V]
    for u in grants:
        while u != 38:
            k = state[u]
            v = D[u][k]
            state[u] = (k + 1) % 3
            books[u].append(248 + k)
            if v < 38:
                books[v].append(251 + slots[v].index(u))
            u = v
    return state, {str(i): row.hex() for i, row in enumerate(books) if row}


def intervals(w, previous, slots):
    """From an issue at 8 to the next issue through that same door."""
    history = [
        [slots[u][x - 251] for x in bytes.fromhex(previous[str(u)]) if x >= 251]
        for u in V
    ]
    assert min(map(len, history)) >= 2
    costs = []
    for a, b, c in zip(w, w[1:], w[2:]):
        costs.append((*history[b][-2:], a, b, c))
        history[b].append(a)
    ticks = [i for i, x in enumerate(w) if x == 8]
    if len(ticks) < 7:
        return ()
    assert [w[t - 1] for t in ticks[1:7]] == [25, 7, 5] * 2
    return tuple(tuple(costs[ticks[j] : ticks[j + 3]]) for j in (0, 3))


def measure(series, table):
    default, unit, rows = table
    prices = {tuple(row[:-1]): row[-1] for row in rows}
    assert len(prices) == len(rows) and default > 0 and min(prices.values()) > 0
    size = len(rows[0]) - 1
    return tuple(
        sum(prices.get(edge[-size:], default) for edge in interval)
        for interval in series
    )


def compare(inverse, flip, cold, rows, selected):
    slots, h0, _ = P["X"]["initial"](1744, flip, cold)
    trans = bytes.maketrans(
        bytes(range(251, 254)), bytes(251 + M["M"]["DOORS"].index(v) for v in slots[11])
    )
    played = {}
    post = Counter()
    assert len(rows) == len(selected)
    for name, word, bids, jobs, arms in rows:
        book = bytes.fromhex(word).translate(trans)
        h = list(inverse[book[:312]])
        # Predict both price trials and the flight before using the start label.
        offer = P["minimum"](h)
        assert list(offer) == bids
        assert len(jobs) == 2
        for pay, (work, probe) in zip(((), offer), jobs):
            ready, out = on_book(h, slots, pay)
            assert out == work
            final, out = on_book(ready, slots, [26])
            assert out == probe and (min(P["count"](out)) >= 3) == (pay == offer)
            assert B["prepare"](final, restore(pay)) == h
        w = flight(h)
        _, moves = on_book(h, slots, [8])
        after = B["release"](h, 8)
        _, later = on_book(after, slots, [26])
        if len(offer) < 2:
            assert P["count"](later)[1] == 0
            post[B["bounded"](after)] += 1
        sequences = []
        for arm, (history, actual, tail) in zip(ORDERS, arms, strict=True):
            restored, expected = on_book(h, slots, arm)
            assert restored == h and history == expected
            assert moves == actual and later == tail
            sequences.append(intervals(w, history, slots))
        p = tuple(name)
        if p in WEIGHTS:
            assert P["count"](jobs[0][1]) == {
                (19, 20): (2, 3),
                (30, 33, 33): (3, 3),
            }.get(p, (4, 3))
        if p == (2, 10, 33):
            assert [len(g) for g in sequences[0]] == [6, 56]
        assert p not in played and selected[p] == offer
        assert B["prepare"](h0, p) == h
        assert on_book(h, slots, M["METER"])[1]["11"] == word
        played[p] = (offer, w, sequences)
    assert post == {2: 64, 3: 196}
    return played


def obstruction(played, cert):
    # row 1 is the second duration less the first. Row 0 compares two first turns.
    def terms(p, i, j):
        return Counter(k[1:] for k in played[tuple(p)][2][i][j])

    initial = terms((12, 19), 5, 0)
    total = Counter()
    for i, p, kind, factor in cert:
        assert len(played[tuple(p)][0]) == 1
        diff = terms(p, i, kind)
        diff.subtract(terms(p, i, 0) if kind else initial)
        for k, n in diff.items():
            total[k] += factor * n
    print("Remaining positive terms", len(+total), sum(total.values()), len(-total))
    assert not -total and len(+total) == sum(total.values()) == 26


WEIGHTS = {
    (19, 20): -2,
    (19, 20, 33): 1,
    (20, 29, 33): 1,
    (20, 30, 33): -1,
    (30, 33, 33): 2,
}


def five(played, h0):
    """Compare transfers using the receiving worker's full recent signed history."""
    answers = []
    for arm in ORDERS:
        total = Counter()
        for p, factor in WEIGHTS.items():
            offer, w, _ = played[p]
            assert offer == ((20,) if p == (19, 20) else ())
            assert w[:10] == [8, 25, 8, 7, 2, 7, 8, 5, 8, 25]
            state = B["prepare"](h0, p)
            history = [[] for _ in V]

            def send(u):
                k = state[u]
                v = D[u][k]
                history[u].append(("pay", v))
                if v < 38:
                    history[v].append(("receive", u))
                state[u] = (k + 1) % 3
                return v

            for g in arm:
                history[g].append(("grant",))
                while g != 38:
                    g = send(g)
            assert state == B["prepare"](h0, p)
            # Allow even a local indication of when the flight starts.
            for words in history:
                words.append(("launch",))
            history[8].append(("grant",))
            for a, b, c in zip(w, w[1:], w[2:10]):
                assert send(a) == b and D[b][state[b]] == c
                total[a, b, c, tuple(history[b])] += factor
        answers.append((sum((+total).values()), sum((-total).values())))
        if arm == ORDERS[4]:
            assert not -total and len(+total) == 8 and max(total.values()) == 1
    assert [n for _, n in answers] == [17, 13, 14, 16, 0, 9, 17]
    print("Positive and negative remainders", answers)


def clocks(played):
    seen = Counter()
    for p, (offer, w, seq) in played.items():
        if p in CONTROLS:
            continue
        ticks = [i for i, v in enumerate(w) if v == 8]
        assert len(ticks) == 7
        payers = [w[j - 1] for j, v in enumerate(w) if v == 25]
        assert payers[:5] == [8, 8, 26, 32, 8]
        assert [i for i, x in enumerate(payers, 1) if x == 8] == [1, 2, 5]
        assert [v for v in w if v in (8, 25)][:12] == [
            8,
            25,
            8,
            8,
            8,
            25,
            25,
            25,
            8,
            8,
            8,
            25,
        ]
        a, b, c = ticks[0], ticks[3], ticks[6]
        first, second = [
            Counter(zip(w[i:j], w[i + 1 : j + 1])) for i, j in ((a, b), (b, c))
        ]
        assert first < second and max(second.values()) == 1
        seen[(b - a, c - b)] += 1
    assert sum(seen.values()) == 260
    print("Turn lengths", len(seen), min(seen), max(seen))
    assert not played[()][2][0] and all(played[p][2][0] for p in CONTROLS[1:])


def stats(played, fit):
    five(played, P["opening"]()[0])
    clocks(played)

    obstruction(played, fit["obstruction"])
    for n in (1, 0):
        family = {p: s for p, (bid, w, s) in played.items() if len(bid) == n}
        print("Bids", n, len(family))
        assert len(family) == (115 if n else 145)
        frozen = fit["joint"]
        pairs = [measure(t, frozen) for seq in family.values() for t in seq[:6]]
        extra = [measure(seq[6], frozen) for seq in family.values()]
        print(
            "Six orders",
            Counter(pairs).most_common(4),
            min(min(k) for k in pairs),
            max(max(k) for k in pairs),
        )
        print(
            "New order",
            Counter(extra).most_common(4),
            min(min(k) for k in extra),
            max(max(k) for k in extra),
        )
        if n:
            assert set(pairs) == {(301, 301)}
            assert extra.count((301, 301)) == 98
            assert measure(family[1, 17, 33][6], frozen) == (301, 373)
            assert min(map(min, extra)) == 279 and max(map(max, extra)) == 373
            for i, key in ((2, "three"), (5, "six")):
                table = fit[key]
                assert all(
                    measure(s[i], table) == (table[1],) * 2 for s in family.values()
                )
            print("New order tied", sum(a == b for a, b in extra))
        else:
            assert min(map(min, pairs)) == 187 and max(map(max, pairs)) == 408
            assert min(map(min, extra)) == 261 and max(map(max, extra)) == 434
            assert pairs.count((301, 301)) == 246 and extra.count((301, 301)) == 32
            print(
                "Nearest",
                sum(150 <= a <= 151 and 150 <= b <= 151 for a, b in pairs),
                sum(150 <= a <= 151 or 150 <= b <= 151 for a, b in pairs),
            )
    for p in [(12, 19), (12, 29), (2, 10, 33), (1, 20, 33), *CONTROLS]:
        offer, w, seq = played[p]
        print(
            p,
            offer,
            w.count(8),
            len(w) - 1,
            [j for j, x in enumerate(w) if x == 8],
            list(map(len, seq[5])),
            [measure(t, fit["joint"]) for t in seq],
        )
    for i in range(7):
        a, b = [played[p][2][i][0] for p in ((12, 19), (12, 29))]
        assert (a == b) == (2 <= i <= 5)
        print("Same at", i + 1, a == b)


def main():
    fit = check_inputs()
    T["balance"]()
    selected = menu()
    inverse = {w[:312]: h for w, h in M["M"]["check"]().items()}
    assert len(inverse) == 10622
    raw = decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == RAW
    panels = json.loads(raw)
    assert [p[0] for p in panels] == [False, True]
    left, right = [compare(inverse, *data, selected) for data in panels]
    assert left == right
    stats(left, fit)
    return left


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if sys.argv[1:] == ["--native"]:
        assert acquire() == decompress(FILE.read_bytes())
        print("All native books match.")
    else:
        main()
