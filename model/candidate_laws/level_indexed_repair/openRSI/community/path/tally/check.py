"""Conditional measurements of B at exterior matches, scheduled from P's record."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import accumulate, product
import json
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
THREE = run_path(str(HERE.parent / "check.py"))
BUY = run_path(str(HERE.parents[1] / "forecast.py"))
FOUR = BUY["R"]
DIGEST = "c259b1e5baada6092a31ff792514503c6f138b59d5e5ee14ef9fe7bd76911040"


def read(row):
    """Verify signed records. Align by the directed ordinal of P's issue to A."""
    if row["funds"] in ([9000, 0], [25000, 0]):
        doors, books = THREE["replay"](row)
        trip = THREE["labels"](doors, books)
        states = [x for x, _ in trip]
        # The payback bit can also be checked at the far end of each trip.
        bits = tuple(int(doors[t[-1][0]][t[-1][1]] == THREE["P"]) for _, t in trip[:-1])
        assert set(states[45:66]) == THREE["allowed"](doors)
        p, a = THREE["P"], THREE["A"]
        sends = [i for i, x in enumerate(books[p]) if x == doors[p].index(a)]
        pbits = tuple(
            books[p][i + 1 : j].count(3 + a) for i, j in zip(sends, sends[1:])
        )
        assert set(pbits) == {0, 1}
        start, n, gain = 45, 21, 5
    else:
        assert row["funds"] in (60000, 170000)
        w, doors, words, size, overlaps = FOUR["replay"](row)
        assert overlaps == 0
        states = FOUR["trips"](doors, words, size)
        bits = tuple(int(doors[0][x[0]] == FOUR["P"]) for x in states[1:])
        start, n, gain = 81, 55, 7 if w == 0 else 13
        pbits = BUY["purchases"](row)
    assert pbits == bits
    counts = list(accumulate((1 - 2 * b for b in pbits), initial=0))
    states = states[start:]
    counts = counts[start:]
    assert len(states) == len(counts) and len(states) >= 54 * n
    assert not any(None in x for x in states)
    assert len(set(states[:n])) == n and states[n:] == states[:-n]
    assert {b - a for a, b in zip(counts[:-n], counts[n:], strict=True)} == {gain}
    assert gcd(gain, 36) == 1
    return n, gain, states, counts


def compare(outer, counts, starts):
    """Only exterior reports and P's tally are available in this procedure."""
    times = defaultdict(list)
    rank = []
    for i, x in enumerate(outer):
        rank.append(len(times[x]))
        times[x].append(i)
    for i in starts:
        r = counts[i] % 36
        lo = 1 + r % 6
        hi = 1 + r // 6
        group = times[outer[i]]

        def hit(k):
            return group[rank[i] + k]

        fresh = lo + 1 + counts[hit(lo)] % 6
        yield (
            i,
            hit(lo),
            hit(lo + hi),
            hit(lo + hi + lo),
            hit(lo + lo),
            hit(1),
            hit(fresh),
            hit(fresh + 1 + counts[hit(fresh)] % 6),
        )


def check(row):
    n, gain, states, counts = read(row)
    outer = [(s[0], *s[2:]) for s in states]
    plan = list(compare(outer, counts, range(36 * n)))
    # Uncover B only for scoring the frozen plan.
    b = [s[1] for s in states]
    doors = defaultdict(list)
    for i in range(n):
        doors[outer[i]].append(b[i])
    assert all(len(g) == len(set(g)) and len(g) in (1, 2, 3) for g in doors.values())
    triples = defaultdict(Counter)
    restarts = defaultdict(Counter)
    mid = last = 0
    phases = defaultdict(set)
    first = repeat = ties = reuse = 0
    chance = 0
    back = 0
    for i, j, k, third, m, r, new, again in plan:
        group = doors[outer[i]]
        d = len(group)
        assert all(outer[t] == outer[i] for t in [j, k, third, m, r, new, again])
        phases[states[i]].add(counts[i] % 36)
        triples[outer[i]][b[i], b[j], b[k]] += 1
        restarts[states[i]][b[j], b[new]] += 1
        mid += b[new] != b[k]
        last += b[again] != b[third]
        first += b[r] == b[i]
        back += b[third] == b[i]
        repeat += b[i] == b[j]
        # Third comparison and the control making the second wait equal the first.
        assert (group.index(b[third]) - group.index(b[k])) % d == (
            group.index(b[j]) - group.index(b[i])
        ) % d
        ties += (b[i] == b[j]) == (b[third] == b[k])
        reuse += (b[i] == b[j]) == (b[j] == b[m])
        chance += 2 * (d - 1) * (36 // d**2)
    assert len(phases) == n and all(len(s) == 36 for s in phases.values())
    for x, g in doors.items():
        assert triples[x] == dict.fromkeys(product(g, repeat=3), 36 // len(g) ** 2)
    for start, outcomes in restarts.items():
        d = len(doors[(start[0], *start[2:])])
        assert all(value % 6 == 0 for value in outcomes.values())
        assert len(outcomes) <= min(d * d, 6)
        if d > 1:
            assert max(outcomes.values()) > 36 // (d * d)
    assert mid == last == (432 if n == 21 else 1116)
    assert ties == reuse == 36 * n
    assert first == 36 * (1 if n == 21 else 3)
    assert back == repeat
    assert repeat == 36 * len(doors) == 36 * (9 if n == 21 else 24)
    assert chance % 36 == 0
    return (
        n,
        gain,
        tuple(sorted(Counter(map(len, doors.values())).items())),
        first,
        repeat,
        chance // 36,
    )


def checked_restart(outer, counts, n):
    """The same rule at every comparison. No digit survives a completed wait."""
    times = defaultdict(list)
    rank = []
    for i, x in enumerate(outer):
        rank.append(len(times[x]))
        times[x].append(i)

    def following(i):
        phase = counts[i] % 36
        q = times[outer[i]][rank[i] + 1 + phase % 6]
        target = (phase % 6) * 6 + phase // 6
        for extra in range(36):
            j = q + extra * n
            if counts[j] % 36 == target:
                assert outer[j] == outer[i]
                return j, extra
        raise AssertionError("no matching tally")

    for start in range(36 * n):
        i = start
        path = []
        for _ in range(3):
            i, extra = following(i)
            path.append((i, extra))
        yield path


def predict(outer, counts):
    """One tour of exterior answers and P's count through its closing launch."""
    n = len(outer)
    gain = counts[n] - counts[0]

    def q(i):
        turns, r = divmod(i, n)
        return counts[r] + turns * gain

    positions = defaultdict(list)
    for j, x in enumerate(outer):
        positions[x].append(j)
    for i in range(36 * n):
        group = positions[outer[i % n]]
        d = len(group)
        h, lo = divmod(q(i) % 36, 6)
        if (2 + lo + h) % d:
            yield None
            continue
        move = group.index(i % n) + 1 + lo
        tours, r = divmod(move, d)
        ordinary = i // n * n + tours * n + group[r]
        assert ordinary > i
        extra = ((6 * lo + h - q(ordinary)) * pow(gain, -1, 36)) % 36
        minimum = (lo + h + 2) // d + extra
        yield 36 * ((minimum + 35) // 36)


def extend(short, long):
    assert all(short[k] == long[k] for k in short if k not in ("books", "funds"))
    n, gain, states, counts = read(short)
    nn, gg, full, ledger = read(long)
    assert (n, gain) == (nn, gg)
    assert len(full) >= 159 * n
    assert states[: 54 * n] == full[: 54 * n] and counts[: 54 * n] == ledger[: 54 * n]
    outer = [(x[0], *x[2:]) for x in full]
    forecasts = list(predict(outer[:n], counts[: n + 1]))
    old = list(compare(outer[: 54 * n], counts, range(36 * n)))
    new = list(checked_restart(outer, ledger, n))
    costs = Counter()
    doubles = Counter()
    for (start, j, k, third, *_), path in zip(old, new, strict=True):
        finish = path[1][0]
        assert (ledger[finish] - ledger[start]) % 36 == 0
        if n == 55:
            assert path[0][0] - start != 55
        same = full[finish][1] == full[start][1]
        assert same == (forecasts[start] is not None)
        if same:
            assert finish - start == forecasts[start] * n
            assert (finish - start) % (36 * n) == 0
            doubles[(finish - start) // n] += 1
        for (t, extra), match in zip(path, (j, k, third), strict=True):
            assert (t - match) % n == 0 and full[t] == states[match]
            costs[extra] += 1
    assert sum(costs.values()) == 108 * n
    assert set(doubles) <= {36, 72}
    assert sum(doubles.values()) == 36 * (9 if n == 21 else 24)
    if n == 55:
        group5 = short["sites"][-2] == 5
        assert (
            doubles[36]
            == {(7, False): 670, (7, True): 668, (13, False): 708, (13, True): 684}[
                gain, group5
            ]
        )
    return max(costs), gain, doubles[36], doubles[72]


def main():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    longer = decompress((HERE / "restart.json.gz").read_bytes())
    assert (
        sha256(longer).hexdigest()
        == "7055c97119debaad632de379f6d8a7c5ff4d69cbab4325f71f3c982830673724"
    )
    cases = Counter()
    costs = Counter()
    for short, long in zip(json.loads(raw), json.loads(longer), strict=True):
        cases[check(short)] += 1
        costs[extend(short, long)] += 1
    assert all(k[0] == 35 for k in costs)
    print("Max extra tours, gain, second returns after 36 and 72 tours", costs)
    assert len(cases) == 3 and sorted(cases.values()) == [6, 6, 12]
    print(
        "period, tally gain, group sizes, first repeats, clock repeats, expected disagreements"
    )
    for result, copies in sorted(cases.items()):
        print(result, "on", copies, "books")
    print(
        sum(key[0] * 36 * m for key, m in cases.items()),
        "starts. No disagreement on the third wait.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
