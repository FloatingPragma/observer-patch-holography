"""Check the timed grants and both forecasts from signed tickets, offline."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
X = run_path(str(HERE.parent / "read.py"))
D = X["DOORS"]
V = range(38)
PAIRS = {1744: (34, 37), 519: (33, 34)}
SETTINGS = tuple(product((1, 4), (1, 4), (5, 6)))
HASH = {
    "../two": "35e2fb7e0c7be86fed4d5c36f8bb280885b4b5b0d345cee66c6cf11f7a16927e",
    "books": "ef75343bf378374971ffe7b4468fcf80bc306ec48d1fe6b7e58ebd01904c11c1",
    "echo": "b51273eff32fc6ff74cb055d1110e2f895c71435f98c0a6f58401dfbbec7b05b",
}


def load(name):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == HASH[name]
    return json.loads(raw)


def compact(page):
    assert len(page) == 38
    return {str(i): s for i, s in enumerate(page) if s}


def flight(slot, hand, lane, grants, page):
    hand, lane, z = X["replay"](hand, slot, grants, lane)
    assert z == compact(page)
    return hand, lane


def routed(slot, hand, lane, settings, part, *, amount=5):
    """Reconstruct the exact cuts. Group receipts by delivery, not by payer name."""
    fired, page, last = part
    hand = hand.copy()
    issued = [bytearray() for _ in V]
    money = [0] * 32 + [3, 3, 2, 3, 3, 2]
    received = [0] * 38
    due = dict(zip((34, 37, 0), settings, strict=True))
    log = {}
    while any(money):
        incoming = [set() for _ in V]
        for u in range(lane, 38, 2):
            for _ in range(min(money[u], 3)):
                d = hand[u]
                v = D[u][d]
                issued[u].append(248 + d)
                hand[u] = (d + 1) % 3
                money[u] -= 1
                if v != 38:
                    assert u not in incoming[v]
                    incoming[v].add(u)
        lane ^= 1
        for v in range(lane, 38, 2):
            for j, u in enumerate(slot[v]):
                if u in incoming[v]:
                    money[v] += 1
                    received[v] += 1
                    issued[v].append(251 + j)
            if v in due and received[v] >= due[v]:
                log[str(v)] = [received[v], len(issued[v])]
                del due[v]
                money[v] += amount if v == 0 else 1
    assert not due and fired == log
    assert [b.hex() for b in issued] == page
    return flight(
        slot, hand, lane, [0] * (6 - amount) + [1] * (5 if amount == 2 else 6), last
    )


def counts(pages):
    return tuple(
        sum(x < 251 for row in pages for x in bytes.fromhex(row[i])) for i in V
    )


def receipts(slot, page, v):
    return tuple(slot[v][b - 251] for b in bytes.fromhex(page[v]) if b >= 251)


def positions(page, v):
    return tuple(j for j, b in enumerate(bytes.fromhex(page[v])) if b >= 251)


def mark(slot, page):
    return tuple(
        receipts(slot, page, v)[i - 1] for v, i in [(7, 3), (16, 2), (31, 8), (0, 8)]
    )


def forecast(a, b, k):
    return (
        20 if a == 1 else 2,
        19 if b == 1 else 5,
        36 if a == b else 18,
        5 if a == b and k == 5 else 3,
    )


def signal(seed, slot, hand, lane, source, part):
    warm, alone = part
    previous = hand
    hand, lane = flight(
        slot, hand, lane, [32, 33, 34, 35, 36] * 3 + [56 - source], warm
    )
    _, _, [path] = X["RUN"](D, slot, hand, [source])
    hand, lane = flight(slot, hand, lane, [source], alone)
    if seed == 1744 and source == 26:
        assert path == [26, 17, 4, 17, 18, 11, 18, 31, 18, 17, 26, 37, 38]
    elif seed == 1744:
        assert path[-5:] == [19, 16, 27, 36, 38]
    elif source == 26:
        assert path == [26, 37, 38]
    else:
        assert path == [30, 29, 34, 38]
    assert hand == previous and counts(part) == (9,) * 37 + (6,)
    return lane, path[-2]


def contrast(ref):
    # Work with the pages before the final payment. Sides and analyser are
    # simultaneous recorded outputs in the sense of one trial, never one time.
    for flip in (False, True):
        slot = [sorted(s, reverse=flip) for s in X["SLOTS"]]

        def get(a, b, k):
            return ref[1744, flip, 0, (a, b, k)][1]

        for a, b, k in SETTINGS:
            page = get(a, b, k)
            runs = [get(x, y, j) for x, y, j in SETTINGS]
            assert all(
                (page[7] == p[7]) == (a == x) and (page[37] == p[37]) == (b == y)
                for p, (x, y, j) in zip(runs, SETTINGS, strict=True)
            )
            assert all(
                (page[31] == p[31]) == ((a == b) == (x == y))
                for p, (x, y, j) in zip(runs, SETTINGS, strict=True)
            )
            assert page[0] == get(5 - a, 5 - b, k)[0]
            assert page[0] != get(5 - a, b, k)[0]
            x, y = positions(page, 0)[7:9]
            assert (y - x) == (3 if k == 6 else 2 if a == b else 1)
            if flip:
                assert mark(slot, page)[-1] == (5 if k == 5 else 3)
            else:
                assert mark(slot, page) == forecast(a, b, k)
                assert receipts(slot, page, 16) == receipts(slot, get(1, b, 5), 16)
                predicted = (
                    (11, 5, 3, 5, 11, 3, 11)
                    + ((5, 3) if k == 5 and a == b else (3, 5))
                    + (11, 5, 3, 11, 5, 3, 11, 5)
                )
                assert receipts(slot, page, 0) == predicted
            if not flip:
                assert positions(page, 0)[4] == (7 if a == b else 8)
        for k in [5, 6]:
            # Distinguishing the two ensembles with the whole signed page.
            eq = Counter(get(x, x, k)[16] for x in (1, 4))
            diff = Counter(get(x, 5 - x, k)[16] for x in (1, 4))
            assert sum((eq | diff).values()) == 3
    # A retrospective reader at 31, for both possible starting lanes.
    sets = {15: {}, 16: {}}
    for (seed, flip, lane, (a, b, k)), (_, page, _) in ref.items():
        if seed == 1744 and k == 5:
            for j in sets:
                sets[j].setdefault((flip, lane, page[31][: 2 * j]), set()).add(a == b)
    assert any(len(z) == 2 for z in sets[15].values())
    assert all(len(z) == 1 for z in sets[16].values())


def check():
    prior = load("../two")
    ref = {}
    total = Counter()
    hits = {}
    local = Counter()
    for echo in (False, True):
        series = ((26, 30, 26), (30, 26, 30)) if echo else ((0, 0),)
        for (seed, flip, cold, rows), key in zip(
            load("echo" if echo else "books"),
            product(PAIRS, (False, True)),
            strict=True,
        ):
            assert (seed, flip) == key
            slots, original, first = X["initial"](seed, flip, compact(cold))
            old, before, _, census = prior[seed - 384]
            assert old == seed
            if not flip:
                assert before == compact(cold)
            pair = PAIRS[seed]
            probes = {tuple(order): z for order, _, (z,) in census}
            plans = product((pair, pair[::-1]), series, SETTINGS)
            for (order, job, (setup, rounds, probe)), (prep, seq, settings) in zip(
                rows, plans, strict=True
            ):
                assert tuple(order) == prep and tuple(job) == settings
                assert len(rounds) == len(seq) * (2 if echo else 1)
                hand, lane = original, first
                for u, page in zip(prep, setup, strict=True):
                    hand, lane = flight(slots, hand, lane, [u], page)
                    assert compact(page) == {str(u): "f9"}
                start = hand
                for i, v in enumerate(seq):
                    if echo:
                        lane, end = signal(seed, slots, hand, lane, v, rounds[2 * i])
                    section = rounds[(2 * i + 1) if echo else i]
                    triggers, main, finish = section
                    x = positions(main, 31)
                    verdict = (x[1] - x[0] == 1) == (x[8] - x[7] == 1)
                    if seed == 1744 and job[2] == 5:
                        assert (x[0], x[7]) == (0, 14)
                    local[seed, job[2], echo] += int(verdict == (job[0] == job[1]))
                    if echo:
                        # Choose only by observed terminal payer, seed and instrument.
                        expected = ref[seed, flip, int(end != 37), settings]
                        assert section == expected
                    elif i == 0:
                        ref[seed, flip, int(prep[-1] % 2 == 0), settings] = section
                    hand, lane = routed(slots, hand, lane, job, section)
                    assert start == hand
                    debits = counts([main, finish])
                    assert sum(debits) == 762 and all(n % 3 == 0 for n in debits)
                    assert debits == counts(ref[1744, False, 0, SETTINGS[0]][1:])
                    total["signals" if echo else "base"] += 1
                    if not echo:
                        h = hits.setdefault((seed, flip, prep == pair, i), [0] * 6)
                        matches = [
                            a == b for a, b in zip(mark(slots, main), forecast(*job))
                        ]
                        h[:5] = [a + b for a, b in zip(h[:5], matches + [all(matches)])]
                        h[5] += int(
                            any(
                                triggers[str(u)][0] != n
                                for u, n in zip((34, 37, 0), job)
                            )
                        )
                flight(slots, hand, lane, [26], probe)
                # Single active pulse, so each intake has one payer, independent
                # of priority. Compare native slot names after decoding.
                old_page = probes[prep]
                for v in V:

                    def decode(code, sl):
                        return [
                            sl[v][x - 251] if x >= 251 else -x
                            for x in bytes.fromhex(code)
                        ]

                    assert decode(probe[v], slots) == decode(
                        old_page.get(str(v), ""), X["SLOTS"]
                    )
                total["probes"] += 1
    assert total == {"base": 128, "signals": 384, "probes": 192}
    for seed, flip, ab, i in hits:
        row = hits[seed, flip, ab, i]
        if not flip:
            expected = [8, 8, 8, 8, 8, 0] if ab and i == 0 else [4, 8, 1, 5, 0, 4]
            if seed == 519:
                expected = [0, 4, 1, 2, 0, 0]
            assert row == expected, row
    assert local == {
        (seed, k, e): n
        for (seed, k), values in {
            (1744, 5): (32, 96),
            (1744, 6): (26, 84),
            (519, 5): (16, 48),
            (519, 6): (16, 48),
        }.items()
        for e, n in enumerate(values)
    }
    contrast(ref)
    print(
        dict(total),
        "Native comparisons. Matches for 7, 16, 31, 0, all, then overshoots",
    )
    for k, r in hits.items():
        print(k, r)
    return hits


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
