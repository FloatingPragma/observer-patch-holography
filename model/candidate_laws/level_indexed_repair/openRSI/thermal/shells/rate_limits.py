"""Delivered comparisons only. See RATE_LIMITS.md. No optimizer is needed."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ONE = run_path(str(HERE / "one_boundary.py"))
COLUMNS = tuple((p, d) for p in range(3) for d in (0, 3))
# Each triple is (receipt at 19, receipt at 40, signed multiplicity).
# Positive weights require 19 to know the receipt of 40. Negative reverse that test.
SHORT = {
    1: [(28, 22, 4), (71, 43, 30), (392, 300, -34)],
    6: [
        (366, 274, 25),
        (373, 277, 6),
        (392, 286, 15),
        (77, 43, -23),
        (191, 142, -10),
        (197, 145, -13),
    ],
}
ROBUST = {
    1: [
        (22, 19, 667),
        (71, 43, 1715),
        (169, 136, 2764),
        (170, 136, 2104),
        (197, 151, -7195),
        (20393, 15451, -55),
    ],
    6: [(168, 130, 318), (20564, 14962, 75), (77, 43, -393)],
}
POOL = {
    1: [(27, 22, 28870), (197, 151, -28378), (20393, 15451, -492)],
    4: [(168, 130, 10175), (20562, 14962, 185), (77, 43, -10360)],
    6: [(20563, 14962, 1422), (77, 43, -1422)],
    7: [(169, 130, 940), (20471, 14875, -940)],
}
LAST = {
    1: [(28, 22, 198), (20421, 15472, 7085), (20562, 15586, 272)],
    4: [(20562, 14962, 67), (77, 43, -67)],
    6: [(168, 130, 2516), (20563, 14962, 342), (77, 43, -2858)],
    7: [(169, 130, 238), (20459, 14869, -37), (20471, 14875, -201)],
}


def gap_vector(m, terms, scale, check_sign=0):
    # Use positive coefficients for the negative of the weighted sum.
    weights = Counter()
    for pos, w in terms:
        weights[pos] += scale * w
    assert sum(weights.values()) == 0
    running = 0
    tally = Counter()
    for i in range(max(weights), 1, -1):
        running += weights[i]
        if check_sign:
            assert running * check_sign >= 0
        tally[ONE["prices"](m, i)] += running
    assert all(key in COLUMNS or not value for key, value in tally.items())
    return tuple(tally[c] for c in COLUMNS)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def certificate(records, rows):
    # For SHORT, ROBUST and POOL this certifies 0 > A + zD - B.
    # For LAST the left side is the target expression in RATE_LIMITS.
    zero = (0,) * 6
    A = B = D = zero
    for row, triples in rows.items():
        f, g = records[row]
        for i, j, w in triples:
            assert 0 < i < len(f) and 0 < j < len(g)
            assert f[i] >= j if w > 0 else g[j] >= i
            if rows is SHORT:
                assert i <= 396 and j <= 2 * (150 if row == 1 else 144)
        left = [(i, w) for i, j, w in triples]
        right = [(j, w) for i, j, w in triples]
        if rows is LAST and row == 1:
            # Subtract 1511*(2*a[20394]+3*a[20393]-5*b[15451]).
            left.extend([(20394, -3022), (20393, -4533)])
            right.append((15451, -7555))
        sign = (1 if row == 1 else -1) if rows is ROBUST else 0
        a = gap_vector(f, left, -1, sign)
        b = gap_vector(g, right, 1, -sign)
        A = add(A, a)
        if row == 1:
            B = tuple(-v for v in b)
            first = a
        else:
            D = add(D, b)
    assert min(A) >= 0 and min(D) > 0
    if rows is ROBUST:
        # Even individual gaps can vary. 1/400 = 0.25% relative error.
        assert min(first) > 0 and max(a) < 0
        assert all(399 * x + 401 * y >= 0 for x, y in zip(first, a, strict=True))
        assert all(399 * 25 * d >= 401 * 24 * b for b, d in zip(B, D, strict=True))
    return max(Q(b, d) for b, d in zip(B, D, strict=True))


def first_only(n, f, g, r):
    # Prices are in local units. Convert only 40's increments, then add the origin.
    def dates(m, steps, last, origin, multiplier):
        prices = dict(zip(COLUMNS, steps, strict=True))
        prices[0, 2] = 11
        y = [None, Q(origin)]
        for i in range(2, last + 1):
            y.append(y[-1] + multiplier * prices[ONE["prices"](m, i)])
        return y

    a = dates(f, (20, 44, 11, 32, 11, 23), 198, 0, Q(1))
    b = dates(
        g,
        (11, 43, 11, 37, 11, 52),
        r,
        (11, -43, -43, -66, -66, -64, -51)[n - 1],
        Q(150, r),
    )
    assert all(a[i] > b[f[i]] for i in range(1, 199) if f[i] > 0)
    assert all(b[j] > a[g[j]] for j in range(1, r + 1) if g[j] > 0)


def repeat(s, laps, rev, f, g):
    # First proof, and a witness that keeps strict precedence on all seven.
    ONE["signed_reply"](s, laps, rev)
    assert all(words == laps[0][0] for words, _ in laps)
    book = s["event"](laps[0][0], 8)
    assert len(book) == 1091
    # Committed intakes at 8 end at postings 1083 and 1086.
    assert all(book[i - 1] >= 3 > book[i] for i in (1083, 1086))
    assert sum(v >= 3 for v in book[:1086]) == sum(v >= 3 for v in book[:1083]) + 1
    for m, size, start in [(f, 198, 197), (g, 150, 151)]:
        word = [ONE["prices"](m, i) for i in range(start + 1, start + size + 1)]
        assert all(
            ONE["prices"](m, i) == word[(i - start - 1) % size]
            for i in range(start + 1, len(m))
        )
    for k in range(1, 104):
        assert g[150 * k + 1] == 198 * k - 1 and f[198 * k] == 150 * k - 2
        assert ONE["prices"](f, 198 * k) == (0, 0)


def check():
    seven = run_path(str(HERE / "seven.py"))
    panels = seven["S"]["T"]["READ"](HERE / "seven.json.gz", seven["DIGEST"])
    for rev, (key, *runs) in zip((False, True), panels, strict=True):
        assert key == [rev, 0, 0, 0, 113, 118] and len(runs) == 7
        records = {}
        for n, ((grants, start, *laps), _) in enumerate(runs, 1):
            r = seven["allocations"]()[tuple(grants)]
            assert r == (150 if n == 1 else 147 if n <= 3 else 144)
            assert start == [121, 122] and len(laps) == 104
            assert all(tuple(map(len, m)) == (198, r) for _, m in laps)
            f, g = records[n] = [
                [0] + [v - start[1 - i] for _, m in laps for v in m[i]] for i in (0, 1)
            ]
            first_only(n, f, g, r)
            ONE["control"](f, g, r)
            if n == 1:
                repeat(seven, laps, rev, f, g)
        assert certificate(records, SHORT) == Q(1357, 1303) < Q(25, 24)
        assert certificate(records, ROBUST) == Q(355991, 343572)
        pooled = certificate(records, POOL)
        assert pooled == Q(786762, 769099) < Q(1023, 1000)
        assert pooled**1000 < Q(25, 24) ** 557
        assert certificate(records, LAST) < Q(127125, 124558)
        print(
            "priority reversed",
            rev,
            "linear passes one, fails two. All 103 returns constrained.",
        )
    ONE["check"]()
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
