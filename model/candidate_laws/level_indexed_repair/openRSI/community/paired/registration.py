"""Recover a complete ordered past from the feeder and two final external doors."""

from itertools import combinations
from operator import itemgetter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "free.py"))
P = run_path(str(HERE / "predict.py"))
OUT = (4, 5, 7, 9, 10, 11)
K = 285


def choose(level):
    return {2: (5, 10), 202: (4, 11)}[level]


def rows(d):
    # Enumerate all possible preceding words ending at each final report.
    compact = [[i if i < 12 else -1 for i in r] for r in d[:12]]
    left = P["ORBITS"]["openings"](compact)
    assert d[1][2] == 12 and len(left) == 108990
    for start in sorted(left):
        if start not in left:
            continue
        s = start
        tour = []
        bits = []
        for _ in range(865):
            left.remove(s)
            tour.append(s)
            v = 1
            hand = list(s)
            while v < 12:
                hand[v] = (hand[v] + 1) % 3
                v = d[v][hand[v]]
            bits.append(int(v == 12))
            s = tuple(hand)
        assert s == start and sum(bits) == 342
        word = 0
        for bit in bits:
            word = 2 * word + bit
        for s, bit in zip(tour, bits, strict=True):
            yield s, word
            word = (word % (1 << 864)) * 2 + bit
    assert not left


def make(level, d):
    cases = list(rows(d))
    n = len(cases)
    assert n == 108990

    # With arbitrarily many full cycles available, only one pair works.
    def distinct(sites, width):
        read = itemgetter(*sites)
        mask = (1 << width) - 1
        return len({(read(s), word & mask) for s, word in cases})

    pair = choose(level)
    assert [g for g in combinations(OUT, 2) if distinct(g, 865) == n] == [pair]
    assert distinct(pair, K - 1) < n
    full = {2: 244, 202: 256}[level]
    assert distinct(OUT, full - 1) < n == distinct(OUT, full)
    read = itemgetter(*pair)
    lookup = {(read(s), word % (1 << K)): s for s, word in cases}
    assert len(lookup) == n
    return lookup


def predict(level, d, slots, lookup, feeder, reports):
    # Only the two final reports and 12's suffix enter the key.
    send, reply = d[12].index(1), slots[12][1]
    got = False
    k = word = 0
    for symbol in reversed(feeder):
        if symbol == reply:
            assert not got
            got = True
        elif symbol == send:
            word += int(got) << k
            got = False
            k += 1
            if k == K:
                break
    assert k == K and len(reports) == len(choose(level))
    final = lookup[reports, word]
    s = final
    survey = []
    compact = [[i if i < 12 else -1 for i in row] for row in d[:12]]
    for _ in range(865):
        survey.append(s)
        s = P["ORBITS"]["advance"](compact, s, 1)
    assert s == final
    return survey


def verify(r, d, slots, answer):
    tapes = [bytes.fromhex(w) for w in r["words"]]
    n = tapes[1].count(slots[1][12])
    assert n >= 512 + 865
    it, last = F["R"]["cleared_prefix"](tapes, (d, slots), 1, r.get("phase", 0))
    assert not any(
        v < 12 and d[v][last[v]] == u
        for u, v in enumerate(d[i][last[i]] for i in range(12))
    )
    for k in range(512, n):
        if k >= n - 865:
            assert answer[k - n] == tuple(last)
        u, v = 12, 1
        while v < 12:
            assert next(it[v]) == slots[v][u]
            expected = (last[v] + 1) % 3
            last[v] = next(it[v])
            assert last[v] == expected
            u, v = v, d[v][last[v]]
    assert tuple(last) == answer[0] and all(next(x, None) is None for x in it)


def main():
    trials = F["read"]("moved") + F["read"]("phase")
    for level in (2, 202):
        chart = lookup = None
        count = 0
        for row in trials:
            if row["level"] != level:
                continue
            d, slots = F["R"]["contacts"](row, 1)
            if chart is None:
                chart = d
                lookup = make(level, d)
            assert chart == d
            reports = tuple(
                next(k for k in reversed(bytes.fromhex(row["words"][v])) if k < 3)
                for v in choose(level)
            )
            answer = predict(
                level, d, slots, lookup, bytes.fromhex(row["words"][12]), reports
            )
            verify(row, d, slots, answer)
            count += 1
        assert count == 30
        print(
            level, choose(level), K, "bits and two doors", count * 865, "matching dates"
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
