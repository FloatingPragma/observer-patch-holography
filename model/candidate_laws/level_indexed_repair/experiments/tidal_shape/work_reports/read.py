"""Infer the outer report gaps from four work readings on the reserve apparatus."""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path

RESERVE = (
    Path(__file__).resolve().parents[2]
    / "particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/reserve"
)
WORK = run_path(str(RESERVE / "work/read.py"))
ECHO = run_path(str(RESERVE / "echo.py"))
RELEASE = ECHO["R"]


def distance(x, y, n):
    return min((x - y) % n, (y - x) % n)


def replies(pair, side, j):
    # Echo slot e follows the first of two near replies two contacts apart.
    offset = 3 if side == 1 else 1
    return sum((j - e + offset) % 8 in (0, 2, 5) for e in pair)


def savings(pair, side):
    start = 1 if side == 1 else 4
    return tuple(
        sum(replies(pair, side, j + start + k) for k in range(4)) - 2 for j in range(8)
    )


def decoder(side):
    lookup = defaultdict(list)
    for pair in combinations_with_replacement(range(8), 2):
        w = savings(pair, side)
        assert all(x + y == 2 for x, y in zip(w[:4], w[4:], strict=True))
        lookup[w[:4]].append(pair)
        assert distance(*pair, 8) == gap(w[:4])
    assert Counter(map(len, lookup.values())) == {1: 32, 4: 1}
    # Flat savings can hide one exceptional cut in any of the four positions.
    assert all(
        any([j for j, w in enumerate(key) if w != 1] == [i] for key in lookup)
        for i in range(4)
    )
    return lookup


def gap(savings4):
    assert len(savings4) == 4
    k = sum((w - 1) ** 2 for w in savings4)
    return (4, 1, 2, 3, 0)[k]


def clock(lab, row, end):
    """P's dates on receipt of H and at the last receipt before the next issue."""
    _, h, _, _, b = lab["ids"][:5]
    door = lab["near"][0].index(h)
    intake = lab["priority"][0]
    received, closed, marks = {}, {}, {}
    bit = False
    group = credit = 0
    for op in bytes.fromhex(row["words"][0]):
        if op < 3:
            if op == door:
                group += 1
                if group > end:
                    break
            continue
        credit += 1
        closed[group] = credit
        peer = intake[op - 3]
        if peer == h:
            assert group not in received
            received[group] = credit
            marks[group] = row["front"][0][credit - 1]
        if group == 3 and peer == b:
            bit = True
    assert all(j in received for j in range(1, end + 1))
    return 1 if bit else 2, received, closed, marks


def project(clock, j):
    count, phase = divmod(j - 165, 8)
    return clock[165 + phase] + 14 * count


def forecast(w, earlier, tables):
    side, received, closed, marks = earlier
    assert closed[172] - closed[164] == 14
    options = tables[side][w]
    if len(options) > 1:
        assert w == (1,) * 4
        info = tuple(marks[j + 1] - marks[j] - 1 for j in range(165, 168))
        options = [
            p for p in options if tuple(replies(p, side, j) for j in range(3)) == info
        ]
    (pair,) = options
    expected = []
    for origin in range(221, 277, 8):
        dates = []
        for offset in pair:
            j = origin + offset
            launch = project(closed, j - 3)
            dates.append(
                (
                    j,
                    j - 2,
                    project(received, j) - launch,
                    project(received, j),
                    project(closed, j),
                )
            )
        expected.append(dates)
    return expected


def verify(lab, row, tests, registrations, tables):
    # No phase label, lead, destination or outer registration enters the forecast.
    w = tuple(t[""]["fresh"] - t["outer"]["fresh"] for t in tests[:4])
    delta = gap(w)
    expected = forecast(w, clock(lab, row, 172), tables)

    prices = WORK["score"](lab, row, tests)
    assert tuple(prices[:4]) == w and sum(prices) == 8
    assert sum((x - 1) ** 2 for x in prices) == 2 * sum((x - 1) ** 2 for x in w)
    # Check the signs independently using H's two reply streams.
    _, branches = RELEASE["C"]["buyer"](lab, row, 1, 280)
    signs = [
        tuple(sum(word[i - 1 : i + 3]) - 1 for word in branches)
        for i in range(221, 229)
    ]
    k = sum((x - 1) ** 2 for x in w)
    assert Counter(signs) == Counter(
        {(0, 0): k, (1, 1): k, (1, 0): 4 - k, (0, 1): 4 - k}
    )

    answers = []
    for outer, pair in zip((7, 9), registrations, strict=True):
        assert ECHO["deliver"](lab, row, outer) == pair
        answers.append(ECHO["observed"](lab, row, pair))
    _, received, closed, _ = clock(lab, row, 276)
    actual = []
    gaps = set()
    for origin in range(221, 277, 8):
        dates = []
        for book in answers:
            (j,) = [i for i in book if origin <= i < origin + 8]
            dates.append((j, *book[j], received[j], closed[j]))
        actual.append(sorted(dates))
        gaps.add(
            tuple(
                distance(dates[0][i], dates[1][i], n)
                for i, n in ((0, 8), (3, 14), (4, 14))
            )
        )
    assert actual == expected
    (answer,) = gaps
    assert answer[0] == delta
    return w, k, answer, actual


def check():
    tables = {s: decoder(s) for s in (1, 2)}
    for w, pairs in tables[1].items():
        moved = {tuple(sorted((i + 1) % 8 for i in p)) for p in pairs}
        assert moved == set(tables[2][w])
    prices = WORK["archive"](RESERVE / "work/prices.json.gz", WORK["PRICES"])
    echoes = WORK["archive"](RESERVE / "echoes.json.gz", ECHO["DIGEST"])
    gaps, contrasts, totals = Counter(), Counter(), Counter()
    for (lab, rows), cost, reports in zip(
        RELEASE["panels"]("books"), prices, echoes, strict=True
    ):
        outcomes = {}
        for row in rows:
            if row["q"] != 342 or row["selector"] == "none":
                continue
            label = row["selector"] + str(row["d"])
            w, k, result, actual = verify(lab, row, cost[label], reports[label], tables)
            gaps[result[0]] += 1
            totals.update(date[2] for cycle in actual for date in cycle)
            outcomes[row["d"], row["selector"]] = k, result, row
        assert len(outcomes) == 16
        for d in (-2, 0, 2):
            x, a, first = outcomes[d, "C"]
            y, b, second = outcomes[d, "D"]
            assert [
                u - v for u, v in zip(first["stock"], second["stock"], strict=True)
            ] == [0] * 7 + [1, 0, -1]
            assert first["stock"][6] - first["stock"][8] == d
            assert RELEASE["segment"](lab, first, 1, 31) == RELEASE["segment"](
                lab, second, 1, 31
            )
            if d == 0:
                assert a == b
            else:
                assert x + y == 4 and x - y == d
                assert a[0] - b[0] == d and a[2] - b[2] == 2 * d
                contrasts[d, a[2], b[2]] += 1
    assert gaps == {0: 8, 1: 16, 2: 16, 3: 16, 4: 8}
    assert totals == {4: 217, 5: 679}
    assert contrasts == {(2, 5, 1): 2, (2, 6, 2): 2, (-2, 1, 5): 2, (-2, 2, 6): 2}
    print("64 openings, contact gaps", sorted(gaps.items()))
    print("896 later returns, receipt spans", sorted(totals.items()))
    print("Matched source reversal at intake close", sorted(contrasts.items()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
