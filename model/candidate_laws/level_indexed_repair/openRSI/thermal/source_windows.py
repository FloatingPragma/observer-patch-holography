"""Use only the paired payment books, the declared openings and rational bounds."""

from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BOOK = run_path(str(HERE / "books.py"))
WINDOW = run_path(str(HERE.parent / "phase_marks/enclosed.py"))["window"]
CYCLES = run_path(str(HERE / "repeat.py"))["CYCLES"]
CUTS = (1, 4, 7, 10, 12)
EXPECTED = (
    (5, 33, 3, 13, 4, 23),
    (36, 60, 14, 22, 25, 41),
    (63, 91, 23, 33, 43, 62),
    (94, 109, 34, 39, 64, 74),
)


def nested(words, first, issues):
    # Use local order and payment edges only. No cross-site grant times.
    from graphlib import TopologicalSorter

    edges = run_path(str(HERE.parent / "phase_marks/catch_up.py"))["predecessors"]
    graph = {}
    for start, end in edges(words):
        graph.setdefault(end, set()).add(start)
    past = {}
    for event in TopologicalSorter(graph).static_order():
        past[event] = {event}.union(*(past[u] for u in graph.get(event, ())))
    receipts = [(40, i) for i, v in enumerate(words[40], 1) if v > 0]
    f = [(10, i) for i in first]
    chain = [f[12], receipts[3], receipts[6], f[22], f[32], receipts[9]]
    assert all(a in past[b] and a != b for a, b in zip(chain, chain[1:]))

    assert receipts[0] in past[10, issues[3]]
    assert (10, issues[61]) in past[receipts[9]]
    assert (10, issues[22]) in past[receipts[3]]
    assert receipts[6] in past[10, issues[42]]
    assert Q(28 - 23) < Q(62 - 4, 9) < Q(13, 2) < Q(43 - 23, 3) < Q(23 - 16)

    # A constructive offset range at receipt period 13 and issue period 2.
    lower, upper = [], []
    for i, entry in enumerate(issues):
        event = (10, entry)
        for j, receipt in enumerate(receipts):
            if event in past[receipt]:
                lower.append(2 * i - 13 * j)
            if receipt in past[event]:
                upper.append(2 * i - 13 * j)
    assert (max(lower), min(upper)) == (5, 6)
    print(
        "First payments fail. All issues allow offset between", max(lower), min(upper)
    )


def read(key, initial, paired):
    first, marked = BOOK["read"](initial, paired, key[0], True)
    if key[3]:
        assert first.count(1) == 9
        return
    ids = tuple(BOOK["IDS"]) + (42,)
    slots = BOOK["D"]["PLAN"]["slots"](key[0])
    words = {u: [] for u in ids[:-1]}
    admissions, issues = [], []
    for row in paired:
        for i, u in enumerate(ids[:-1]):
            first_new = True
            for x in bytes.fromhex(row[i]):
                if x >= 3:
                    words[u].append(slots[u][x - 3])
                else:
                    words[u].append(-ids[BOOK["LINKS"][i][x]])
                    if u == 10:
                        issues.append(len(words[10]))
                        if first_new:
                            admissions.append(len(words[10]))
                            first_new = False
    words = {u: tuple(w) for u, w in words.items()}
    assert words[40] == (23, -23, 23, -42, 23, -42) * 4
    assert len(admissions) == 40 and len(issues) == 78
    nested(words, admissions, issues)
    assert [j for j, row in enumerate(paired[:20], 1) if row[7]] == [
        2,
        5,
        8,
        13,
        14,
        19,
    ]
    assert admissions[8] == issues[15] and admissions[14] == issues[27]
    assert all(words[10][j - 1] == -42 for j in (admissions[3], admissions[23]))
    for starts, bits in ((admissions, bytes(x == 1 for x in first)), (issues, marked)):
        yes = bytes(j in admissions and words[10][j - 1] == -42 for j in starts)
        assert yes == bits * 2 and BOOK["lags"](bits) == (1,) + (0,) * (len(bits) - 1)
    rows = []
    for a, b in zip(CUTS[:-1], CUTS[1:], strict=True):
        lo, hi = WINDOW(words, (40, 23, 10), a, b)
        endpoints = [lo, hi]
        for dates in (admissions, issues):
            selected = [j for j, k in enumerate(dates, 1) if lo <= k <= hi]
            assert selected == list(range(selected[0], selected[-1] + 1))
            assert len(selected) < len(dates) // 2
            endpoints.extend((selected[0], selected[-1]))
        rows.append(tuple(endpoints))
    assert tuple(rows) == EXPECTED
    assert all(a[1] < b[0] for a, b in zip(rows, rows[1:]))
    return rows


def cost(n, m, d, error):
    alpha = Q(n, n - 1)
    r = max(0, m - d)
    eta = (m - 1) * error
    a = alpha * (r - Q(m, n)) - eta * r
    b = (alpha + eta) * r
    if a <= 0:
        return Q(0)
    # Lower round the square root, then certify by squaring.
    scale = 10**7
    root = Q(isqrt(int(a / b * scale**2)), scale)
    assert root**2 <= a / b < (root + Q(1, scale)) ** 2
    return 2 * a * root / (3 * m)


def short_interval(n, d, m, limit):
    h = Q(2, 5)
    v = Q(1, n - 1)
    r, alpha, e = m - d, Q(n, n - 1), Q(3 * (m - 1), 1000)
    a = alpha * (r - Q(m, n)) - r * e
    b = (alpha + e) * r
    minimum = v * (a - 4 * h**2 * b) / m
    assert minimum > 0
    assert minimum * sum((h * limit) ** j / factorial(j) for j in range(32)) > d - 1


def pulse(n, sizes):
    # All distinct pairs in one turn have two sign mismatches.
    for j in range(1, n):
        sign = [1] * n
        sign[0] = -1
        assert sum(sign[i] * sign[(i + j) % n] for i in range(n)) == n - 4
    gaps = sum(m - 1 for m in sizes)
    assert gaps == (33 if n == 20 else 64)
    assert gaps * (Q(4, n) - Q(1, 2000)) > Q(13, 2)
    assert 144 * (Q(13, 2) - 1) == 792
    c = Q(735, 1000)
    assert 6 * Q(3, 10) ** 2 < c**2 and 6 < (2 / c) ** 2 < 12
    assert 144 * (Q(13, 2) / c - 1) > 1129
    level = Q(3 * 1224, 64)
    assert Q(13, 2) / c - Q(1, 3) - 4 * level / 27 == Q(1, 98) > 1 / (2 * level)
    assert level > 6

    # Reflection in one uniform ray. Off-diagonal transition probabilities
    # are all 4/n^2. The lift preserves all sampled phase differences.
    off = Q(4, n**2)
    assert (1 - Q(2, n)) ** 2 + (n - 1) * off == 1

    def work(lift, ratio):
        energy = [0] + [i + lift * n for i in range(1, n)]
        assert [x % n for x in energy] == list(range(n))
        mass = [ratio**x for x in energy]
        initial = sum(x * p for x, p in zip(energy, mass, strict=True)) / sum(mass)
        return off * (sum(energy) - n * initial)

    assert work(0, Q(1)) == work(2, Q(1)) == 0
    assert 0 < work(0, Q(1, 2)) < work(1, Q(1, 2)) < work(2, Q(1, 2))


def one_unit():
    # A different funding program from the paired cycles above.
    replay = run_path(str(HERE.parent / "phase_marks/catch_up.py"))
    cut, first, final, _ = replay["records"]()
    assert cut[10] == 114
    early, late = final[37], final[36]
    changed = {
        u: [i for i, (x, y) in enumerate(zip(w, late[u], strict=True), 1) if x != y]
        for u, w in early.items()
        if w != late[u]
    }
    assert changed == {8: [54, 55], 3: [111, 113], 10: [179, 180]}
    for n, w in ((37, early), (36, late)):
        e = n == 37
        assert len(first[n][10]) == (185 if e else 180)
        assert w[10][178:180] == ((-42, 23) if e else (23, -42))
        assert w[3][110:113] == ((10, -8, 8) if e else (8, -8, 10))
        assert first[n][8][53:55] == ((3, -3) if e else (-3, 3))
        assert w[8][:53].count(3) == 18 and w[8][:53].count(-3) == 8
        p, q = w[38].count(21), w[38].count(23)
        assert (p, q) == (6, 21) and Q(20, 9) * (4 * p + q) == 100
        assert 103 - 100 < Q(164, 9)
        path = [(8, 54)]
        path += [(8, 55), (3, 113)] if e else [(3, 111), (3, 112), (3, 113)]
        path += [(3, 114), (10, 182), (10, 183)]
        edges = set(replay["predecessors"](w))
        assert all(pair in edges for pair in zip(path, path[1:]))
        assert w[10][181:183] == (3, -23)
        cuts = (1, 4, 7, 10, 13, 22)
        assert [WINDOW(w, (40, 23, 10), a, b) for a, b in zip(cuts, cuts[1:])] == [
            (7, 28),
            (33, 55),
            (60, 82),
            (91, 105),
            (111, 183),
        ]

    def cosine(x, threshold):
        # cos(f(x) + 2f(x/2)), checking the sign before squaring.
        a, b = 1 - x, 1 - x / 2
        y = 2 * b**2 - 1
        assert y > 0 and a * y > threshold
        assert (a * y - threshold) ** 2 > (1 - a**2) * (1 - y**2)

    cosine(Q(1, 5), Q(1, 40))
    cosine(Q(1, 10), Q(45, 100))
    # cos(arccos(.45) + arcsin(1/3)) > .1 using sqrt(8/9) > .94
    # and sqrt(1-.45^2) < .90.
    a = Q(45, 100)
    assert Q(94, 100) ** 2 < Q(8, 9) and 1 - a**2 < Q(9, 10) ** 2
    assert a * Q(94, 100) - Q(9, 10) / 3 > Q(1, 10)
    assert Q(3, 2) * Q(1, 15) ** 2 * (1 - Q(10, 15)) == Q(1, 450)
    assert 450 * Q(1, 10) / Q(735, 1000) > 61
    print("One unit, three reports. Receipts 1 to 22 enclose both comparisons.")


def check():
    one_unit()
    short_interval(20, 7, 11, 19)
    short_interval(39, 10, 20, 21)
    assert 288 * Q(314159, 100000) * Q(483, 1000) / 19 > 23
    openings = BOOK["archives"]()
    cases = BOOK["D"]["loads"](HERE / "cycles.json.gz", CYCLES)
    assert [tuple(k) for k, _, _ in cases] == BOOK["KEYS"]
    rows = [read(k, openings[tuple(k)], paired) for k, _, paired in cases]
    assert rows[0] == rows[2] and rows[1] is rows[3] is None
    for n, d, i, strict, noisy in (
        (20, 7, 2, Q(515, 1000), Q(483, 1000)),
        (39, 10, 4, Q(925, 1000), Q(828, 1000)),
    ):
        sizes = [w[i + 1] - w[i] + 1 for w in rows[0]]
        pulse(n, sizes)
        for error, threshold in ((0, strict), (Q(3, 1000), noisy)):
            result = sum(cost(n, m, d, error) for m in sizes)
            assert result > threshold
            assert not any(cost(n, m, n, error) for m in sizes)
            print(n, "dates, counts", sizes, "error", error, "cost / v >", threshold)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
