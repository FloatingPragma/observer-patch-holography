"""An event-matched displacement test at 7 and a constant tidal inversion control."""

from collections import Counter
from fractions import Fraction as F
from math import asin, sin, sinh, sqrt
from pathlib import Path
from runpy import run_path
import sys

CONTACT = run_path(str(Path(__file__).resolve().with_name("contact.py")))
TRAFFIC, LOOP, BOOKS, read = (CONTACT[k] for k in ("TRAFFIC", "LOOP", "BOOKS", "read"))
HERE = LOOP / "local"
OLD = run_path(str(HERE / "read.py"))
SLOT = run_path(str(TRAFFIC / "prefix/issue_pair/reverse/adjust.py"))
assert SLOT["UNIT"] == 1536


def events():
    roster = read(TRAFFIC / "books.json.gz", BOOKS)
    data = OLD["data"]()
    assert set(data) == set(roster) and len(data) == 2
    left, right = data.values()
    assert left == right
    name = next(iter(data))
    base = roster[name]
    assert base["roster"]["7"][1] == [0, 16, 18]
    c, d = base["opening"]["7"][2:4]
    assert (c, d) == (94, 94)
    counts = Counter()
    for launch in (0, 1):
        groups, codes = {}, Counter()
        for row in left[f"48/{launch}"]["arms"].values():
            prefix = row["journals"]["7"]["events"]
            pages = OLD["credits"](prefix)
            full = OLD["word"](row["all"], 7)
            proposed = dict(SLOT["chart"](7, full))
            indices = [pages[t]["version"] - c - d - 1 for t in (261, 262, 263)]
            start = pages[260]
            assert start["version"] - c - d - 1 == 330 and full[330] == 5
            assert start["contact"][1:] == [0, 74]
            assert proposed[334] - proposed[330] == 10 * SLOT["UNIT"]
            assert indices == [334, 335, 336]
            assert [full[i] for i in indices] == [3, 4, 5]
            assert [pages[t]["contact"][1:] for t in (261, 262, 263)] == [
                [2, 105],
                [2, 83],
                [0, 75],
            ]
            times = [proposed[i] for i in indices]
            assert [v - times[0] for v in times] == [0, 1536, 3072]
            assert [pages[t]["clock"]["credit"] for t in (261, 262, 263)] == [
                261,
                262,
                263,
            ]
            for t in (261, 262, 263):
                mark = pages[t]["latestForeignCredit"]
                prior = OLD["pre"](row, 7, t)
                assert groups.setdefault((t, mark), prior) == prior
            v = pages[262]["latestForeignCredit"]
            assert pages[261]["latestForeignCredit"] == 146
            assert pages[263]["latestForeignCredit"] == v
            codes[v] += 1
        assert len(groups) == 7 and codes == {146: 5, 148: 9, 149: 4}
        counts.update(codes)
    assert counts == {146: 10, 148: 18, 149: 8}
    return counts


def bounds():
    skew = F(1, 32)
    error = F(1, 32)
    low = (F(1, 3) - skew) / (1 + skew)
    high = (F(2, 3073) + skew) / (1 - skew)
    assert low == F(29, 99)
    large = low * (1 - F(4, 7) * (1 - low)) - error
    small = high * F(11, 7) + error
    assert small < F(1, 12) < F(1, 8) < F(1, 7) < large
    # Independent delays for the two putative separation readings.
    first = (F(1, 2) - error) * F(7, 11) * (1 - skew) - skew
    second = error * F(7, 3) * (1 + skew) + skew
    assert second < F(1, 8) < F(1, 4) < first
    # Flat controls. With unbounded rate ratio, the shifted gaps can be equal.
    assert F(1, 3072) < error and 3071 * F(1, 1536) == 2 - F(1, 1536)
    return large, small, first, second


def fundamental(x, k):
    if k > 0:
        return sin(x * sqrt(k)) / sqrt(k)
    if k < 0:
        return sinh(x * sqrt(-k)) / sqrt(-k)
    return x


def ratio(p, k):
    return fundamental(p, k) / fundamental(1, k)


def zeros(fn, a, b):
    # Increasing function. Clipping extends the trace beyond the feasible interval.
    for _ in range(60):
        m = (a + b) / 2
        if fn(m) < 0:
            a = m
        else:
            b = m
    return (a + b) / 2


def recover(q):
    def eigenvalues(p):
        return [zeros(lambda k: ratio(p, k) - v, -1, 1) for v in q]

    p = zeros(lambda t: -sum(eigenvalues(t)), 0, 1)
    ks = eigenvalues(p)
    assert abs(sum(ks)) < 1e-9
    assert all(abs(ratio(p, k) - v) < 1e-12 for k, v in zip(ks, q, strict=True))
    return p, ks


def product(a, b):
    return [
        [sum(u * v for u, v in zip(row, col, strict=True)) for col in zip(*b)]
        for row in a
    ]


def inverse(a):
    b = [list(row) + [float(i == j) for j in range(3)] for i, row in enumerate(a)]
    for i in range(3):
        k = max(range(i, 3), key=lambda j: abs(b[j][i]))
        b[i], b[k] = b[k], b[i]
        b[i] = [z / b[i][i] for z in b[i]]
        for j in range(3):
            if j != i:
                b[j] = [v - b[j][i] * u for v, u in zip(b[j], b[i], strict=True)]
    return [row[3:] for row in b]


def control():
    # A supplied constant tensor with axes rotated in the x,y plane.
    axes = [[0.6, -0.8, 0], [0.8, 0.6, 0], [0, 0, 1]]
    speeds = [[2, 1, 3, 1], [1, 1, 0, 2], [1, -1, 2, 3]]
    k = [0.75, -0.25, -0.5]

    def positions(t):
        return product(
            axes,
            [
                [fundamental(t, u) * v for v in row]
                for u, row in zip(k, speeds, strict=True)
            ],
        )

    for p in (0.37, 0.5, 0.8, 1 - 1 / 3072):
        end, mid = positions(1), positions(p)
        q = product([r[:3] for r in mid], inverse([r[:3] for r in end]))
        assert abs(q[0][1] - q[1][0]) < 1e-12
        # Diagonalize the nontrivial two by two block.
        avg = (q[0][0] + q[1][1]) / 2
        half = sqrt(((q[0][0] - q[1][1]) / 2) ** 2 + q[0][1] ** 2)
        time, values = recover([avg + half, avg - half, q[2][2]])
        assert abs(p - time) < 1e-11
        assert max(abs(a - b) for a, b in zip(k, values, strict=True)) < 1e-8
        assert abs(sum(q[i][i] for i in range(3)) / 3 - p) <= p * (1 - p) / 14
        assert abs(q[0][1] * (values[0] - values[1]) / (2 * half) - 0.48) < 1e-8
        held = product(q, [[row[3]] for row in end])
        assert max(abs(held[i][0] - mid[i][3]) for i in range(3)) < 1e-12
    # Two directions cannot distinguish a flat clock from this trace-free alternative.
    h = sqrt(0.5)
    alt = asin(sin(h) / 2) / h
    assert abs(ratio(alt, 0.5) - 0.5) < 1e-12
    assert alt < 0.47 and ratio(alt, -1) < 0.42


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--orders"]):
        raise SystemExit(
            "Enable assertions. Optional --orders repeats both calendar checks."
        )
    print("Reports of 54 at 7 on tick 262", events(), flush=True)
    print("Unshifted lower, shifted upper and two inferred bounds", bounds())
    control()
    print("Constant tidal inversion and held-displacement controls passed")
    if sys.argv[1:]:
        print(run_path(str(HERE / "times.py"))["check"](OLD["data"]()))
