"""Two local power measurements with exact integer arithmetic."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE.parent / "spatial_reading/read.py"))
L = S["L"]
INPUTS = {
    "start": "78d9274acc607335983425715109b1c91977c77f2c5576b6d8340156d8b60156",
    "both": "8a03bac398158f663e90f6dcfdf808706156aac140afe665e6fba9ee631bb154",
    "control": "833a1be337b579ef540795202d15544d5029d3fb3efc81af2fb0d07908ae9ad7",
    "records": "211cf7091d74efecfab3fae6ee6fd2d30bd1a8e5e3cffd6b0ddcaf48517fb1f6",
}
BLANK, A, B, PAIR = (False, False), (True, False), (False, True), (True, True)


def records():
    for name, digest in INPUTS.items():
        raw = decompress((S["LOCAL"] / (name + ".json.gz")).read_bytes())
        assert sha256(raw).hexdigest() == digest
        for flip, cold, _, runs in json.loads(raw):
            slots, _, _ = L["X"]["initial"](1744, flip, cold)
            for job, data in runs:
                yield name, flip, job, L["Books"](slots, data[3]), data[2]


def gaps(g, v, n, m):
    """Receipts strictly between consecutive issues, after the first m*n issues."""
    ticks = g.ticks[v][m * n : m * (n + 1) + 1]
    assert len(ticks) == m + 1
    return tuple(y - x - 1 for x, y in zip(ticks, ticks[1:]))


def pickup(g, v, n):
    x = gaps(g, v, n, 15)
    assert sum(x) == 15
    # Payments from 0 at ordinal 7n+1 through 7n+8 on this contact.
    stamps = g.sent[0][v][7 * n : 7 * n + 8]
    start = 21 * n + {3: 1, 11: 2, 5: 3}[v]
    assert stamps == g.ticks[0][start - 1 : start + 21 : 3] and len(stamps) == 8
    points = g.got[v][0][7 * n : 7 * n + 8]
    y = tuple(
        sum(a < tick < b for tick in g.ticks[v]) for a, b in zip(points, points[1:])
    )
    assert sum(y) == 15
    return x, y


def power(words):
    """Twice fifth-root power in 1,sqrt(5) and seventh-root power via autocorrelations."""
    x, y = words

    def corr(w, i):
        return sum(a * w[(j + i) % len(w)] for j, a in enumerate(w))

    z = tuple(sum(x[i::5]) for i in range(5))
    c, d, e = (corr(z, i) for i in range(3))
    return (2 * c - d - e, d - e), tuple(corr(y, i) for i in range(4))


def powers(pair):
    return tuple(zip(*(power(w) for w in pair), strict=True))


def combine(a, b, blank):
    if isinstance(blank, int):
        return a + b - blank
    return tuple(combine(*p) for p in zip(a, b, blank, strict=True))


def check_rank(pickups):
    """Circular convolution determinant reduced by every nontrivial cyclotomic factor."""
    factors = {
        15: (
            ([1, 1, 1], [-27, 30]),
            ([1] * 5, [10, -1, 2, 24]),
            ([1, -1, 0, 1, -1, 1, 0, -1, 1], [6, -8, 6, -1, 2, 0, -6, 7]),
        ),
        7: (([1] * 7, [3, 5, 2, 3, 2, 6]),),
    }
    for clock, n in enumerate((15, 7)):

        def column(key):
            return [
                [a - b for a, b in zip(u[clock], v[clock], strict=True)]
                for u, v in zip(pickups[key], pickups[BLANK], strict=True)
            ]

        x, y = column(A), column(B)
        if n == 7:
            # Independent cross term at 11 from the two blank-subtracted sequences.
            assert x[1] == [-1, 0, 0, 0, 0, 0, 1] and y[1] == [0, 0, 1, -1, 0, 0, 0]
        det = [
            sum(
                x[0][j] * y[1][(i - j) % n] - x[1][j] * y[0][(i - j) % n]
                for j in range(n)
            )
            for i in range(n)
        ]
        for poly, expected in factors[n]:
            tmp = det.copy()
            while len(tmp) >= len(poly):
                top = tmp[-1]
                for i, c in enumerate(poly):
                    tmp[i - len(poly)] -= top * c
                assert tmp.pop() == 0
            assert tmp == expected and any(tmp)
        print("Rank two at all", n - 1, "nonconstant harmonics")


def calibrate():
    # The first normal-priority 300/300 discharges with thresholds 0 or 12.
    pickups = {}
    future = {}
    for name, flip, job, g, _ in records():
        if name != "start" or flip:
            break
        a, b, k, one = job
        if k or one != 300 or not {a, b} <= {0, 12} or (a and b):
            continue
        setting = bool(a), bool(b)
        pickups[setting] = tuple(pickup(g, v, 15) for v in (5, 11))
        future[setting] = gaps(g, 25, 18, 9)
    for table in (pickups, future):
        assert set(table) == {BLANK, A, B}
        table[PAIR] = combine(table[A], table[B], table[BLANK])
    check_rank(pickups)
    table = {k: powers(p) for k, p in pickups.items()}
    # Mixed power equals the observed pair minus the additive power forecast.
    predicted = combine(table[A], table[B], table[BLANK])
    mixed = combine(
        table[PAIR],
        tuple(((0,) * len(x), (0,) * len(y)) for x, y in predicted),
        predicted,
    )
    assert mixed == (((-5, 15), (-10, -10)), ((0, -2, 4, -2), (0, 0, -1, 1)))
    for k in table:
        print("Settings", k, "powers", table[k], "later at 25", future[k])
    lookups = [{t[r]: k for k, t in table.items()} for r in range(2)]
    assert all(len(lut) == 4 for lut in lookups)
    for lut in lookups:
        assert all(len({p[i] for p in lut}) < 4 for i in (0, 1))
    return pickups, future, lookups


def check():
    pickups, future, lookups = calibrate()
    passed = Counter()
    other = Counter()
    later = Counter()
    for name, flip, job, g, prefix in records():
        if name == "control":
            key = 34 in job[0], 37 in job[0]
            grants = 2
        elif name == "records":
            key = job[0] == 34, job[0] == 37
            grants = job[1]
        else:
            key = tuple(map(bool, job[:2]))
            grants = 2
        n = 15 + job[2]
        now = tuple(pickup(g, v, n) for v in (5, 11))
        guessed = tuple(lut.get(p) for lut, p in zip(lookups, powers(now), strict=True))
        assert guessed[0] == guessed[1]
        guess = guessed[0]
        # Check that both detector windows precede the later observations.
        t = 12 * (n + 3)
        for v in (5, 11):
            end = max(g.ticks[v][15 * (n + 1)], g.got[v][0][7 * (n + 1)])
            reached = g.front(v, end, True)
            assert reached[18] < g.ticks[18][t - 1]
            assert reached[25] < g.ticks[25][9 * (n + 3)]
        reports = S["reports"](g)
        assert reports[: len(prefix)] == prefix and reports[-1][0] >= t + 24
        observed = [x for x in L["phase_reading"](reports, t, 0) if x < 12]
        word = gaps(g, 25, n + 3, 9)
        for i in (n, n + 1, n + 2):
            assert pickup(g, 3, i) == (
                (2, 0, 2, 0, 2, 0, 2, 0, 2, 0, 3, 0, 0, 2, 0),
                (3, 2, 2, 2, 2, 2, 2),
            )
            assert tuple(pickup(g, v, i) for v in (5, 11)) == now
        if grants == 2:
            assert guess == key and now == pickups[guess]
            a, b = guess
            assert word == future[guess] and observed == [1] * b + [7] * a
            passed[name, guess] += 1
            # Repeat both predictions one period later, even near exhaustion.
            low = n == 33 and (
                name == "control" or (name == "records" and job[3] == 240)
            )
            next_word = gaps(g, 25, n + 4, 9)
            next_pulses = [x for x in L["phase_reading"](reports, t, 0) if x >= 12]
            assert (next_word != word) == low
            if low:
                assert next_pulses == ([13, 22] if b else [])
            else:
                assert next_pulses == [13] * b + [19] * a
            later[next_word != word, next_pulses != [13] * b + [19] * a] += 1
        else:
            assert now[1] == pickups[key][1] and now[0] != pickups[key][0]
            assert observed == ([7] if key == A else [1])
            assert word != future[key]
            if grants == 1 and key == A:
                assert guess == BLANK and word != future[BLANK]
                other["false quiet"] += 1
            else:
                assert guess is None
                other["no match"] += 1
    assert passed == {
        ("start", BLANK): 4,
        ("start", A): 16,
        ("start", B): 16,
        ("start", PAIR): 64,
        ("both", BLANK): 8,
        ("both", A): 40,
        ("both", B): 40,
        ("both", PAIR): 200,
        ("control", BLANK): 6,
        ("control", A): 30,
        ("control", B): 30,
        ("control", PAIR): 30,
        ("records", A): 24,
        ("records", B): 24,
    }
    assert later == {(False, False): 492, (True, True): 38, (True, False): 2}
    print("Repeat at 25/18, errors", later)
    assert other == {"false quiet": 24, "no match": 72}
    print(
        "Both clocks",
        passed.total(),
        "including",
        sum(c for (_, k), c in passed.items() if k == PAIR),
        "pairs",
        other,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
