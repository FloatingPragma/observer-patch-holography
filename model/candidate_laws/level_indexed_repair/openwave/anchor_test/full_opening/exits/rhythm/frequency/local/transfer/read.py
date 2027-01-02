"""Check the published lookup with the source hidden. Standard library only."""

from collections import Counter
from bisect import bisect_right
from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement, pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EXITS = HERE.parents[3]
S = run_path(str(HERE.parent / "start.py"))
T = run_path(str(EXITS / "two.py"))
L = S["L"]
D, X, R, V = L["D"], L["X"], L["R"], L["V"]


def cases():
    raw = decompress((EXITS / "two.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "35e2fb7e0c7be86fed4d5c36f8bb280885b4b5b0d345cee66c6cf11f7a16927e"
    )
    count = 0
    for seed, books, eligible, records in json.loads(raw):
        during = {tuple(p): T["count"](z) for p, _, (z,) in records}
        groups = []
        for a, b in eligible:
            if (
                min(during[a, b]) >= 3
                and min(during[()]) < 3
                and all(min(during[u,]) < 3 for u in V)
            ):
                groups.append((a, b))
        if groups:
            slots, h0, lane = X["initial"](seed, False, books)
            # Count the equal preloads and the outer restoration first.
            for block in ([0, 1] * 6, list(range(32, 38)) * 2):
                assert X["replay"](h0, slots, block)[0] == h0
            count += len(groups)
            for a, b in groups:
                assert [
                    R["price"](X["RUN"](D, slots, h0, p)[0])
                    for p in ((), (a,), (b,), (a, b))
                ] == [0, 1, 1, 2]
                yield seed, slots, h0, lane, a, b
    assert count == 15


def window(hand, slots, lane, full=False, extra=(0, 0), follow=()):
    zero, one = extra
    # Read the same service with the first hand on each posting.
    h = hand.copy()
    stock = [0, 300 + one] + [0] * 36
    credit = [0] * 38
    marks = [0] * 38
    rows = [bytearray() for _ in V]
    paid = 0
    intakes, reports, cuts = [], [], {}
    result = None
    while any(stock):
        incoming = [[] for _ in range(39)]
        for u in range(lane, 38, 2):
            for _ in range(min(3, stock[u])):
                j = h[u]
                v = D[u][j]
                h[u] = (j + 1) % 3
                stock[u] -= 1
                rows[u].append(248 + j)
                paid += u == 18
                incoming[v].append(u)
        lane ^= 1
        for v in range(lane, 38, 2):
            src = incoming[v]
            if not src:
                continue
            for u in src:
                if marks[u] > marks[v]:
                    marks[v] = marks[u]
            # All service choices use whole intakes. Reversing priority
            # permutes receipt slots, preserving the maximum and counts.
            for j, u in enumerate(slots[v]):
                if u in src:
                    rows[v].append(251 + j)
            stock[v] += len(src)
            credit[v] += len(src)
            if v == 11:
                marks[v] = credit[v]
            elif v == 18 and 11 in src:
                assert marks[v] == credit[11]
                reports.append((paid, credit[11]))
            elif v == 32:
                intakes.append((len(rows[v]), len(src), marks[v]))
        for u, target, amount in ((0, 2, 300 + zero), (32, 54, 2)):
            if u not in cuts and credit[u] >= target:
                cuts[u] = (credit[u], len(rows[u]))
                stock[u] += amount
        if result is None and paid >= 360 and credit[32] >= 154:
            result = (
                {str(u): rows[u].hex() for u in V},
                intakes.copy(),
                reports.copy(),
                cuts,
            )
            if not full:
                return result
    assert result is not None and len(cuts) == 2
    end, lane, tail = X["replay"](h, slots, list(range(33, 38)) * 2, lane)
    assert end == X["RUN"](D, slots, hand, [0] * zero + [1] * one)[0]
    if follow:
        recorded = []
        for batch in follow:
            end, lane, page = X["replay"](end, slots, batch, lane)
            recorded.append(page)
        return result, ({str(u): rows[u].hex() for u in V}, tail, recorded)
    probe = X["replay"](end, slots, [26], lane)[2]
    return result, ({str(u): rows[u].hex() for u in V}, tail, probe)


def read(result, slots):
    pages, intakes, reports, _ = result
    singles = {}
    c = 0
    for pos, n, x in intakes:
        c += n
        if n == 1:
            singles[c] = (pos, x)
    assert c >= 154
    book = None
    pulses = [
        t
        for (_, x), (_, y), (t, z) in zip(reports, reports[1:], reports[2:])
        if z - y == 5 or (y - x, z - y) == (4, 3)
    ]
    hits = []
    for i in range(131, 155):
        if any(j not in singles for j in range(i - 5, i + 1)):
            continue
        values = [singles[j][1] for j in range(i - 5, i + 1)]
        # The maximum at launch is at most zero relative to the launch credit.
        # A strictly positive sample is independent of replacing that bound by zero.
        assert values[0] > 0
        choice = S["FIVE"].get(tuple(y - x for x, y in pairwise(values)))
        if not choice:
            continue
        ((a, b, j, w),) = choice
        if book is None:
            book = L["Books"](slots, pages)
            links = dict(zip(book.got[32][25], book.sent[25][32], strict=True))
        pos = singles[i][0]
        claim = None
        if pos in links:
            k = links[pos]
            signs = "".join("+" if z >= 251 else "-" for z in book.rows[25][k - 13 : k])
            claim = S["SEND"].get(signs) == choice[0]
        after = book.front(32, pos + 1, True)[18]
        assert after <= len(book.rows[18])
        now = bisect_right(book.ticks[18], after)
        assert now + 24 <= reports[-1][0]
        due = [t - now for t in pulses if now < t <= now + 24]
        timing = (due[0] if due else None) == w and all(
            sum(k < t <= k + 12 for t in due) == a + b for k in range(13)
        )
        hits.append((i, (a, b), j, claim, timing))
    return hits


def outcome(hits):
    if len(hits) != 24 or any(
        a[1] != b[1] or (b[2] - a[2]) % 6 != 1 for a, b in pairwise(hits)
    ):
        return None
    votes = [h[3] for h in hits if h[3] is not None]
    return hits[0][1], len(votes) == 12 and all(votes), all(h[4] for h in hits)


def tests():
    for seed, slots, h0, base, a, b in cases():
        tests = [(), (a,), (b,), (a, b), (a, a), (b, b)]
        if seed == 1744:
            tests = [()] + [(u,) for u in V] + list(combinations_with_replacement(V, 2))
        for prep in tests:
            hand, paid, _ = X["RUN"](D, slots, h0, prep)
            lane = paid[-1][0] if prep else base
            r = window(hand, slots, lane)
            hits = read(r, slots)
            # A whole-intake maximum is independent of slot permutation.
            # Compare the complete decoder on both recorded priorities.
            reverse = [s[::-1] for s in slots]
            assert read(window(hand, reverse, lane), reverse) == hits
            if hits:
                actual = R["price"](hand)
            else:
                actual = None
            yield seed, (a, b), prep, hits, actual


def native():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "ba6bf22ac42c68a4112da9233cee4470bfae4f74e532a892fdd501187868b081"
    )
    compared = {}
    for seed, flip, cold, panel in json.loads(raw):
        slots, h0, base = X["initial"](seed, flip, cold)
        for prep, (setup, prefix, finish) in panel:
            h, paid, _ = X["RUN"](D, slots, h0, prep)
            assert setup == [b for _, b in paid]
            r, after = window(h, slots, paid[-1][0] if paid else base, True)
            assert json.loads(json.dumps([r, after], sort_keys=True)) == [
                prefix,
                finish,
            ], (seed, flip, prep)
            result = read(r, slots)
            key = (seed, tuple(prep))
            assert compared.setdefault(key, result) == result
    assert len(compared) == 17
    return compared


def check():
    measured = native()
    passed = Counter()
    by_start = Counter()
    seen = set()
    for seed, pair, prep, hits, q in tests():
        key = seed, prep
        assert key not in seen
        seen.add(key)
        if key in measured:
            assert hits == measured[key]
        if not hits:
            continue
        assert seed == 1744 and key in measured
        assert len(hits) == 24
        for _, bits, _, agree, timing in hits:
            passed["32", timing, sum(bits) == q] += 1
            if agree:
                passed["both", timing, sum(bits) == q] += 1
        bits, agree, timing = outcome(hits)
        if agree:
            by_start[any(bits), timing, sum(bits) == q] += 1
            print("Confirmed", prep, bits, "timing", timing, "saving through two", q)
    assert len(seen) == 864 and measured.keys() <= seen
    assert passed == {
        ("32", True, True): 120,
        ("32", False, False): 104,
        ("32", False, True): 48,
        ("32", True, False): 40,
        ("both", True, True): 60,
        ("both", False, True): 24,
        ("both", False, False): 24,
        ("both", True, False): 12,
    }
    assert by_start == {
        (True, True, True): 3,
        (True, False, True): 2,
        (True, False, False): 2,
        (False, True, True): 2,
        (False, True, False): 1,
    }
    print("All 864 preparations checked in both priorities.", passed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
