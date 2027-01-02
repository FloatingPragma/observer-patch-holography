"""Two enclosures test mark-based clocks. Read the six-purchase archive."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = (520, 400, 97, 0, 0, 23)
D = (520, 406, 96, 0, 14, 4)


def arc(mark, i, k, left, right, counts):
    assert 0 < i < k and (k - i) % 3 == 0
    assert (mark[i], mark[k]) == (left, right)
    changes = [(s % 3, mark[s] - mark[s - 1]) for s in range(i + 1, k + 1)]
    assert Counter(delta for _, delta in changes) == {0: counts[0], 3: counts[1]}
    assert len(set(changes)) == 6
    assert sum(counts) == k - i


def prices(f, g, case):
    # Intervals across the first three purchases from the opening.
    if case == D:
        arc(f, 77, 590, 40, 430, (383, 130))
        arc(g, 43, 430, 77, 587, (217, 170))
    if case == C:
        arc(f, 194, 587, 148, 445, (294, 99))
        arc(g, 148, 448, 191, 587, (168, 132))


def control(f, g, L, R, k, copies=6):
    # Date in the station's units. Scale into a common unit for comparison.
    A, B = k * L + (k - 1) * R, k * R + (k - 1) * L
    t = [(k * i + (k - 1) * j) * B for i, j in enumerate(f)]
    u = [(k * i + (k - 1) * j) * A for i, j in enumerate(g)]
    assert t[0] == u[0] == 0 and max(t[-1], u[-1]) < copies * A * B
    assert all(a < b for row in (t, u) for a, b in zip(row, row[1:]))
    # Payment paths carrying the latest receipt of the other station.
    for i, j in enumerate(f):
        if j > 0 and t[i] <= u[j]:
            return 19, i, 40, j
    for i, j in enumerate(g):
        if j > 0 and u[i] <= t[j]:
            return 40, i, 19, j
    # All earlier postings before all later ones at each purchase boundary.
    for h in range(1, copies):
        assert max(t[h * L], u[h * R]) < min(t[h * L + 1], u[h * R + 1])
    # Repeated receipts themselves exhibit these period increments.
    for h in range(1, copies - 1):
        for times, n in ((t, L), (u, R)):
            assert all(
                times[i + n] - times[i] == A * B for i in range(h * n, (h + 1) * n + 1)
            )
    return None


def check(directory=HERE):
    six = run_path(str(directory / "six_cuts.py"))
    data = six["READ"](directory / "six_cuts.json.gz", six["DIGEST"])
    assert [key for key, *_ in data] == [[r, 0, 0, 0, 113, 118] for r in (False, True)]
    for (rev, *_), *rows in data:
        assert len(rows) == 13
        assert tuple(rows[0][0]) == C and tuple(rows[6][0]) == D
        for ix, row in enumerate(rows, 1):
            grant, start, *laps = row
            L, R = six["verify"](row, rev)
            assert start == [121, 122] and len(laps) == 6
            f, g = [
                [0] + [k - start[1 - i] for _, raw, *_ in laps for k in raw[i]]
                for i in (0, 1)
            ]
            assert len(f) == 6 * L + 1 and len(g) == 6 * R + 1
            for index, n, pattern in [
                (0, L, [3, 1, 3, 2, 3, 0]),
                (-1, R, [3, 2, 3, 0, 3, 1]),
            ]:
                assert n % 3 == 0
                assert all(
                    bytes.fromhex(words[index]) == bytes(pattern) * (n // 3)
                    for words, *_ in laps
                )
            if ix in (1, 7):
                assert (L, R) == (198, 150 if ix == 1 else 144)
                prices(f, g, tuple(grant))
            assert control(f, g, L, R, 20) is None
            if ix == 12:
                assert (L, R) == (432, 192)
                assert (f[395], f[643], g[188], g[355]) == (187, 355, 395, 638)
                for k, residual in ((13, -45840), (14, 1056), (20, 439680)):
                    A, B = k * L + (k - 1) * R, k * R + (k - 1) * L
                    left = (248 * k + 168 * (k - 1)) * B
                    right = (167 * k + 243 * (k - 1)) * A
                    assert left - right == residual
        print("Reversed", rev, "13:12 fails the Y=780 enclosure")
    bound = max(F(383, 294), F(130, 99)) * max(F(168, 217), F(132, 170))
    assert bound == F(52, 51) and bound**2 < F(25, 24) < F(25, 24) ** 2
    a, b, c = [F(20 * 198 + 19 * k, 20 * k + 19 * 198) for k in (144, 147, 150)]
    assert a / c == F(139748, 139605) < bound and (b - c) / (a - c) == F(1107, 2234)
    print("20:19 passes all 13 rows at both priorities. Rate ceiling", bound)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
