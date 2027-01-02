"""Read only two native histories for the crossing test. Audit against eight books."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
H = run_path(str(HERE / "headline.py"))
R = H["R"]
DIGEST = "575e83cd6cc10c5485a3198f2675f274035e98e85c27bfed6d947eb241e4b2ea"


def read():
    return R["read"](HERE / "fronts.json.gz", DIGEST)


def clip(raw, start):
    return [[max(0, k - start[1 - i]) for k in row] for i, row in enumerate(raw)]


def lengths(f):
    @cache
    def count(at, i):
        n = f[at][i - 1]
        return 1 + count(1 - at, n) if n else 0

    return tuple(count(at, len(row)) for at, row in enumerate(f))


def guards(f):
    # Offset between the two receipt origins, in units of one exposure.
    a, b = f
    return (
        max(Q(i, len(a)) - Q(j, len(b)) for j, i in enumerate(b, 1) if i),
        min(Q(i, len(a)) - Q(j, len(b)) for i, j in enumerate(a, 1) if j),
    )


def audit(words, rev, f):
    # Check each native stamp against all the signed issue/receipt matches.
    a, b = R["ticks"](words, rev, (19, 40))
    assert a == [(i, j) for j, i in enumerate(f[1], 1) if i]
    assert b == [(i, j) for i, j in enumerate(f[0], 1) if j]


def endpoint(w, side):
    return bytes.fromhex(w[7 * side])


def obstruction(rows):
    # Total commitments are the same. The cuts are supplied separately.
    for side in range(2):
        short = rows[10 * side]
        long = rows[8 - 6 * side]
        initial = short[1]
        assert initial == long[1]
        a, b = short[2:4]
        assert [len(s[1][side]) for s in (a, b, long[2])] == [96, 96, 192]
        assert endpoint(a[0], side) + endpoint(b[0], side) == endpoint(long[2][0], side)
        assert a[1][side] != long[2][1][side][:96]
    for trial in (rows[4], rows[6]):
        w, raw = trial[2]
        a, b = clip(raw, trial[1])
        assert (a[85], a[124], b[84], b[123]) == (85, 124, 83, 122)
        assert endpoint(w, 0)[:250] == (bytes([3, 1, 3, 2, 3, 0]) * 42)[:250]
        d = [v - u for u, v in zip(raw[0], raw[0][1:])]
        assert d[1:124] == [0, 0, 3] * 41
    left, right = (rows[j][2] for j in (4, 6))
    for side, n in enumerate((125, 124)):
        assert left[1][side][:n] == right[1][side][:n]
        assert endpoint(left[0], side)[: 2 * n] == endpoint(right[0], side)[: 2 * n]
    assert Q(125 - 83, 122 - 86) == Q(168, 144)
    # Thirty nested intervals in two copies, using the same reported prefixes.
    for idx in (3, 7):
        w, raw = rows[idx][2]
        for side in range(2):
            assert raw[side][:95] == rows[3][2][1][side][:95]
            assert endpoint(w, side)[:190] == endpoint(rows[3][2][0], side)[:190]
    assert nested(rows, 1, 30) == (45, 49, 1)
    assert Q(15, 11) ** 15 > 104 and 2 * sum(Q(15, 11) ** k for k in range(15)) > 571


def nested(rows, a, steps):
    b, at = 93, 1
    for _ in range(steps):
        row = rows[7 if at == 0 else 3]
        f = clip(row[2][1], row[1])
        assert [len(f[at]), len(f[1 - at])] == [180, 132]
        a, b = next(i for i, m in enumerate(f[1 - at], 1) if m >= a), f[at][b - 1]
        at = 1 - at
        assert 1 <= a < b <= 93
    return a, b, at


def witnesses(rev, rows):
    # Bracket two of 40's intervals with actual receipts of each other payer.
    assert nested(rows, 3, 28) == (45, 52, 1)
    assert Q(15, 11) ** 14 > 76 and Q(15, 11) ** 14 / 31 > Q(247, 100)
    for idx in (3, 7):
        words = rows[idx][2][0]
        ratios = {}
        for u, w in zip(H["D"], words, strict=True):
            if u in (19, 40):
                continue
            send, back = R["ticks"](words, rev, (40, u))
            a = max(j for i, j in back if i <= 3)
            b = min(j for i, j in send if i >= 93)
            c = min(j for i, j in send if i >= 45)
            d = max(j for i, j in back if i <= 52)
            assert a < c < d < b
            tape = bytes.fromhex(w)
            ends = [i + 1 for i, k in enumerate(tape) if k >= 3]
            outer = Counter(tape[ends[a - 1] : ends[b - 1]])
            inner = Counter(tape[ends[c - 1] : ends[d - 1]])
            assert set(outer) == set(inner)
            ratios[u] = max(Q(n, inner[k]) for k, n in outer.items())
            if u == 23 and idx == 3 and not rev:
                assert (a, b, c, d) == (8, 282, 138, 154)
        assert max(ratios.values()) == 31 and len(ratios) == 6
        assert max(ratios[3], ratios[10]) <= 20


def alternatives(histories):
    # A finite decoder trained on the panel. An endpoint can recognize
    # terminal receipts by its own prefix without consulting a future mark.
    ends = {(u, tuple(m)) for f in histories for u, m in enumerate(f)}
    assert len(ends) == 47
    seen = {}
    for f in histories:
        n = list(map(len, f))
        assert sum(n) == 312
        # Dates squared, in fractions of the same exposure. The local
        # squared readings are these numbers times 1 or n[u], respectively.
        dates = [[(Q(0), Q(0))] for _ in f]
        for u, m in enumerate(f):
            for i, j in enumerate(m, 1):
                k = i + j
                key = u, tuple(m[:i])
                terminal = key in ends
                assert terminal == (i == n[u])
                pair = (
                    (Q(1), Q(n[u]))
                    if terminal
                    else (Q(k, 312) ** 2, Q(1, 4 ** (312 - k)))
                )
                assert seen.setdefault(key, pair) == pair
                flat, shell = pair
                dates[u].append((flat, shell / n[u]))
        for u, m in enumerate(f):
            for i, j in enumerate(m, 1):
                for mode in (0, 1):
                    date = dates[u][i][mode]
                    assert date > dates[u][i - 1][mode]
                    assert date > dates[1 - u][j][mode]
    assert len(seen) == 4702
    print("Local prefixes and terminal prefixes", len(seen), len(ends))


def check():
    panel = read()
    assert [k for k, *_ in panel] == [
        [r, 0, 0, c, 113, 118] for r, c in product((False, True), (0, 1))
    ]
    histories = []
    rejected = 0
    for key, *rows in panel:
        rev, cmd = key[0], key[3]
        expected = [[3, x, 10, 1040 - x] for x in range(0, 1041, 104)]
        if cmd:
            expected.extend([[21, 936, b, 104] for b in (10, 38)])
        assert [r[0] for r in rows] == expected
        counts = []
        for idx, ((a, x, b, y), start, *laps) in enumerate(rows):
            assert len(laps) == (3 if idx < 11 else 1)
            h = x if a == 21 else 0
            k = y if b == 38 else 0
            params = [x, y, h, k, -1]
            hands, pred = H["regenerate"](not cmd, rev, cmd, params)
            assert hands == list(H["S"]["START"][cmd])
            for w, raw in laps:
                assert w == pred
                inputs, obs = H["observe"](rev, w)
                assert inputs == params[:4]
                f = clip(raw, start)
                assert list(obs[:2]) == list(map(len, f))
                audit(w, rev, f)
                histories.append(f)
                start = [v + len(r) for v, r in zip(start, raw, strict=True)]
                if idx < 11:
                    lo, hi = guards(f)
                    assert (lo >= hi) == (idx not in (0, 5, 10))
                    rejected += int(lo >= hi)
            assert all(q == f for q in histories[-len(laps) :])
            counts.append(max(lengths(f)))
        if not cmd:
            assert counts == [64, 72, 80, 88, 96, 103, 96, 88, 80, 72, 64]
            obstruction(rows)
            witnesses(rev, rows)
        else:
            assert counts == [64, 64, 60, 58, 56, 53, 56, 58, 60, 64, 64, 65, 71]
            ctrl = rows[-2:]
            assert ctrl[0][1] == ctrl[1][1]
            w1, w2 = (c[2][0] for c in ctrl)
            assert w1[::7] == w2[::7] and w1 != w2
            assert [[a[-1] for a in f] for f in histories[-2:]] == [[106, 200]] * 2
            assert [f[0][4] for f in histories[-2:]] == [1, 4]
        print("priority, command, longest alternating counts", rev, cmd, counts)
    assert len(histories) == 136 and rejected == 96
    print(
        "exposures, receipts, uniform exclusions",
        len(histories),
        sum(sum(map(len, f)) for f in histories),
        rejected,
    )
    alternatives(histories)
    bounds()


def log_lower(x):
    # Positive partial sum of 2 atanh((x-1)/(x+1)).
    a = (x - 1) / (x + 1)
    assert 0 < a < 1
    return 2 * sum(a**j / j for j in range(1, 62, 2))


def bounds():
    c = Q(216, 96)
    assert c == Q(9, 4)
    assert 32 * log_lower(c) > Q(2594, 100)
    for n, gamma, floor in [(1, Q(5, 8), 3243), (3, Q(1, 3), 1729)]:
        assert gamma**2 + Q(n * n, 6) < (1 - gamma) ** 2 * (c * c - 1)
        assert 64 * gamma * log_lower(c) > Q(floor, 100)
    d = Q(15, 11)
    assert Q(3, 8) ** 2 + Q(1, 6) < (1 - Q(3, 8)) ** 2 * (d * d - 1)
    assert 571 * Q(3, 8) * log_lower(d) > Q(664, 10)
    # The high-root control, also for the two new extremes.
    for a in [Q(5, 13), Q(-5, 13), Q(5, 91), Q(-5, 91)]:
        target = Q(1, 25) + Q(1, 500) / (Q(3, 5) - a)
        r = Q(97, 100)
        assert 0 < target < r - r**3
        assert 0 < Q(1, 50) - Q(1, 400) < Q(1, 50) + Q(1, 1600) < r**3
    for slope, upper in ((2, Q(38, 10000)), (3, Q(162, 10000))):
        a = 2 / (slope - Q(5, 3))
        b = 2 / (slope + Q(5, 23))
        m = Q(1, 1 + slope)
        assert a > b > 2 * m
        length = a - b + 2 * m * log_lower((a - 2 * m) / (b - 2 * m))
        assert (64 * length * upper) ** 2 > 1 + slope
    print(
        "dimensionless lower bounds, release, change of release, change of bearing",
        "25.94 32.43 17.29",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
