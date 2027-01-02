"""Two-source transfer from observer books. No simulator or external libraries."""

from collections import Counter
from fractions import Fraction
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

BASE = Path(__file__).resolve().parent
COLD = BASE.parents[2] / "openwave/charge/coverage/signed_exits/arrival/books.json.gz"
N = 972
X = range(N)
IDENTITY = tuple(X)


def read(path, digest):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == digest
    return json.loads(decompress(raw))


def roster():
    opening = read(
        COLD, "fcc5b232301ad7cf4b86bbcc6f33ee2ad089d4d7f54be82483309b15abbd6ac7"
    )["opening"]
    doors = {}
    hands, credits = [], []
    for u, rows in enumerate(opening):
        s = rows[0]["stock"]
        h = rows[0]["hand"]
        date = 0
        for row in rows[1:]:
            if row["kind"] == "credit":
                date += 1
                s += 1
            else:
                assert h == row["contact"][1] and s > 1
                who = row["peer"]
                v = None if who is None else 2 * int(who[0]) + who[1]
                assert doors.setdefault((u, h), v) == v
                h = (h + 1) % 3
                s -= 1
            assert row["clock"]["credit"] == date
        assert s == 1
        credits.append(date)
        hands.append(h)
    assert len(doors) == 114
    slots = {}
    for u in range(38):
        neighbours = sorted(v for d in range(3) if (v := doors[u, d]) is not None)
        for j, v in enumerate(neighbours):
            slots[u, v] = j
    return (tuple(hands), tuple(credits)), doors, slots


def census(rows):
    start, doors, slots = roster()

    def walk(state, source):
        hand, dates = map(list, state)
        words = [bytearray() for _ in range(38)]
        u = source
        before = dates[u]
        for _ in range(10000):
            d = hand[u]
            words[u].append(248 + d)
            hand[u] = (d + 1) % 3
            v = doors[u, d]
            if v is None:
                assert 32 <= u < 38
                record = [before, dates[source], [w.hex() for w in words]]
                return (tuple(hand), tuple(dates)), record, u
            dates[v] += 1
            words[v].append(251 + slots[v, u])
            u = v
        raise AssertionError("trip exceeded the bound")

    states, index, nxt, outputs, readings = [start], {start[0]: 0}, [], [], []
    exits = [(u, d) for (u, d), v in doors.items() if v is None]
    assert sorted(exits) == [(u, 1) for u in range(32, 38)]
    for i, state in enumerate(states):
        pair, _ = rows[i]
        destinations, sponsors, channels = [], [], []
        for u, actual in enumerate(pair):
            child, guess, outlet = walk(state, u)
            assert guess == actual
            if child[0] not in index:
                index[child[0]] = len(states)
                states.append(child)
            destinations.append(index[child[0]])
            sponsors.append(actual[2][u])
            # Measure the channel at the six outlet books alone, then
            # check the result against the complete routed forecast.
            claims = [
                v for v, d in exits for op in bytes.fromhex(actual[2][v]) if op % 8 == d
            ]
            assert claims == [outlet]
            channels.append(6 * u + claims[0] - 32)
        nxt.append(destinations)
        outputs.append(tuple(sponsors))
        readings.append(channels)
    assert len(rows) == len(states) == N
    # Recover classes by sponsor words and possible future comparisons.
    counts, classes = [], [0] * N
    for _ in range(5):
        names = {}
        keys = [(outputs[i], classes[a], classes[b]) for i, (a, b) in enumerate(nxt)]
        classes = [names.setdefault(k, len(names)) for k in keys]
        counts.append(len(names))
    assert counts == [326, 867, 962, 971, N]
    # Separate reversed-order acquisition, never used to form the table.
    for i, (state, (_, held)) in enumerate(zip(states, rows, strict=True)):
        # Predict the full 38 words and both local dates by training
        # transitions alone. Compare also against the contact walker.
        when = state[1][0]
        for sponsor in (1, 1, 0, 1):
            word = rows[i][0][sponsor][2][0]
            when += sum(b % 8 >= 3 for b in bytes.fromhex(word))
            i = nxt[i][sponsor]
        old, new, test_words = rows[i][0][0]
        assert held == [when, when + new - old, test_words]
        for u in (1, 1, 0, 1, 0):
            state, guess, _ = walk(state, u)
        assert held == guess
    return tuple(zip(*nxt)), readings


def then(a, b):
    return tuple(b[i] for i in a)


def inverse(t):
    assert tuple(sorted(t)) == IDENTITY
    x = [None] * N
    for i, j in enumerate(t):
        x[j] = i
    return tuple(x)


@cache
def power(t, n):
    result = IDENTITY
    for _ in range(n):
        result = then(result, t)
    return result


def analyse(actions, fields):
    a, b = actions
    balanced = then(a, b)
    assert balanced == then(b, a) and power(balanced, 6) == IDENTITY
    assert all(power(balanced, k) != IDENTITY for k in (2, 3))
    assert tuple(sorted(a)) == IDENTITY
    d = then(a, inverse(b))
    rev = inverse(d)
    assert power(a, 162) == power(b, 162) == IDENTITY
    # Access every relative shift with equal total funding and no inverse.
    powers = [IDENTITY]
    for _ in range(162):
        powers.append(then(powers[-1], b))
    left, shift = IDENTITY, IDENTITY
    for j in range(162):
        assert then(left, powers[162 - j]) == shift
        shift = then(shift, d)
        left = then(left, a)
    assert power(d, 162) == IDENTITY and all(power(d, k)[0] for k in (81, 54))
    marginals = Counter(v for pair in fields for v in pair)

    @cache
    def matrix(left, right):
        return Counter(
            (p, q)
            for x, y in zip(left, right, strict=True)
            for p in fields[x]
            for q in fields[y]
        )

    trace, fixed, repeated, skew = [], [], [], []
    # Independent predictor. Update all twelve profiles by integer stencil,
    # with denominator 4**k. No paths or random draws in this calculation.
    weights = [[int(q in pair) for q in range(12)] for pair in fields]
    alphabet = range(12)
    assert len(marginals) == 12
    for k in range(5):
        ref = power(balanced, k)
        direct = Counter()
        raw = Counter()
        repeat = Counter()
        # Enumerate every sequence as two actual donor choices per block.
        for word in product(range(2), repeat=2 * k):
            end = IDENTITY
            for u in word:
                end = then(end, actions[u])
            counts = matrix(ref, end)
            direct.update(counts)
            raw.update(matrix(IDENTITY, end))
            if word[::2] == word[1::2]:
                repeat.update(counts)
        expected = Counter()
        for i in X:
            for p in fields[i]:
                for q in alphabet:
                    expected[p, q] += weights[i][q]
        assert expected == direct
        weights = [
            [
                weights[d[i]][q] + 2 * weights[i][q] + weights[rev[i]][q]
                for q in alphabet
            ]
            for i in X
        ]
        assert all(direct[p, q] == direct[q, p] for p, q in direct)

        def connected(tab, total):
            assert all(
                sum(tab[p, q] for q in range(12)) == 2 * total * marginals[p]
                for p in range(12)
            )
            diagonal = sum(tab[p, p] for p in range(12))
            return str(
                Fraction(diagonal, N * total)
                - Fraction(sum(n * n for n in marginals.values()), N * N)
            )

        trace.append(connected(direct, 4**k))
        fixed.append(connected(raw, 4**k))
        repeated.append(connected(repeat, 2**k))
        skew.append(max(abs(raw[p, q] - raw[q, p]) for p, q in raw))
    assert Fraction(fixed[1]) < 0 and skew[1] > 0
    assert Fraction(repeated[2]) > Fraction(repeated[1])
    assert all(
        x > y > 0 for x, y in zip(map(Fraction, trace), map(Fraction, trace[1:]))
    )
    print("972 classes, 1944 transitions, 972 separate reversed forecasts")
    print("balanced", trace)
    print("fixed", fixed, "skew", skew)
    print("repeated", repeated)
    remaining = set(X)
    signs, totals = [], []
    while remaining:
        j = min_x = min(remaining)
        alt = [0] * 12
        sums = [0] * 12
        for r in range(162):
            remaining.remove(j)
            for q in fields[j]:
                alt[q] += (-1) ** r
                sums[q] += 1
            j = d[j]
        assert j == min_x
        signs.append(alt)
        totals.append(sums)
    assert len(signs) == 6
    alternating = Fraction(sum(v * v for part in signs for v in part), N * 162)
    floor = Fraction(sum(v * v for part in totals for v in part), N * 162) - Fraction(
        sum(v * v for v in marginals.values()), N * N
    )
    assert alternating == Fraction(32, 6561)
    assert floor == Fraction(941, 13122)
    print("alternating weight", alternating, "stationary floor", floor)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    analyse(
        *census(
            read(
                BASE / "books.json.gz",
                "9065ee25e2dcac94db4743781686693c391eb67114f44c48a6e33f08ac09d8af",
            )
        )
    )
