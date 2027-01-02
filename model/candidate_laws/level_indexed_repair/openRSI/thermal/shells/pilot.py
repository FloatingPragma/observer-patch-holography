"""Check the 31 alternating returns and the conditional pilot budgets."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "fronts.py"))
PAST = run_path(str(HERE.parent / "past_93.py"))
RATE = Q(15, 11)


def returns(marks):
    # One-based receipt indices. Each step takes the earliest carried update.
    c, b = [1], []
    at19, at40 = marks
    for _ in range(31):
        b.append(next(i for i, m in enumerate(at19, 1) if m >= c[-1]))
        c.append(next(i for i, m in enumerate(at40, 1) if m >= b[-1]))
    assert c == [1 + 3 * i - i % 2 for i in range(32)]
    assert b == list(range(2, 93, 3))
    assert (c[15], b[15], c[16]) == (45, 47, 49)
    for k in range(15):
        # Outer 40 interval, intervening 19 interval, inner 40 interval.
        assert at19[b[k] - 1] >= c[k] and at40[c[31 - k] - 1] >= b[30 - k]
        assert at40[c[k + 1] - 1] >= b[k] and at19[b[30 - k] - 1] >= c[30 - k]

    def date(i):
        return i + at40[i - 1]

    assert [date(i) for i in (1, 3, 45, 49, 91, 93)] == [1, 5, 89, 96, 180, 185]
    for base in (2, 3):
        assert Q(base**185 - base, base**96 - base**89) > base**89


def control(words, marks):
    # Equal-rate dates in units of one round trip. All comparable endpoint
    # receipts differ by at least one unit and alternate with local issues.
    dates = []
    for side, m in enumerate(marks):
        w = F["endpoint"](words, side)
        assert len(w) == 2 * len(m)
        assert all(k >= 3 for k in w[::2]) and all(k < 3 for k in w[1::2])
        dates.append([0] + [i + j for i, j in enumerate(m[:-1], 1)] + [312])
    for side, m in enumerate(marks):
        for i, j in enumerate(m, 1):
            assert dates[side][i] > max(dates[side][i - 1], dates[1 - side][j])


def bounds():
    q = RATE
    # Lower bounds on 1 + u, first without geometry, then with |B| < 1.
    assert (1 - Q(2, 5)) / (1 + Q(2, 5)) / q == Q(11, 35)
    for u, edge, whole in [(0, 5241, 39035), (Q(56061, 100000), 7396, 55042)]:
        assert u**2 < Q(11, 35)
        inner = 1
        for _ in range(14):
            inner = q * inner + 1 + u
        outer = q * inner + 1 + u
        assert (outer - inner) / 2 == q**14 * (q + u) / 2
        assert outer == q**15 + (1 + u) * sum(q**k for k in range(15))
        assert edge < 100 * (outer - inner) / 2 < edge + 1
        assert whole < 100 * outer < whole + 1
        if u:
            assert (outer - inner) / 2 > 73 * Q(101, 100)
    # Synthetic two-setting angular check with lambda = 0, r_t = 1, r_s = 2.
    # Squared lapse at t equals 1 - 2M in each trial.
    high, low = Q(1, 3), Q(225, 259)
    k = (1 + high) / high
    assert 0 < high < low < 1 and k == q**2 * (1 + low) / low
    assert k == 2**3 * Q(1, 2) and (k - q**2) / (q**2 * (k - 1)) == high / low


def check():
    priorities = []
    for key, *rows in F["read"]():
        if key[3]:
            continue
        rev = key[0]
        assert key == [rev, 0, 0, 0, 113, 118]
        priorities.append(rev)
        assert [row[0] for row in rows] == [
            [3, x, 10, 1040 - x] for x in range(0, 1041, 104)
        ]
        for i, (_, start, first, *_) in enumerate(rows):
            words, raw = first
            marks = F["clip"](raw, start)
            assert list(map(len, marks)) == [96 + 12 * i, 216 - 12 * i]
            F["audit"](words, rev, marks)
            control(words, marks)
            if i in (3, 7):
                returns(marks)
        assert rows[3][1] == rows[7][1]
        left, right = rows[3][2], rows[7][2]
        common = PAST["common_past"](left[0], right[0], rev)
        for side, station in enumerate((19, 40)):
            assert len(common[station]) == 186
            assert left[1][side][:93] == right[1][side][:93]
        assert (
            Q(len(right[1][0]) * len(left[1][1]), len(left[1][0]) * len(right[1][1]))
            == RATE**2
        )
    assert priorities == [False, True]
    bounds()
    print("Both priorities, 31 returns, conditional pilot counts 52/390 and 73/550")
    print("Equal-rate example, first and last 4 and 5, whole interval 184")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
