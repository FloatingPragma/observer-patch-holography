"""Exact checks on the three-tick bound and two attaining devices."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "records.py"))
FOUR = run_path(str(HERE / "four.py"))


def bound(m, q, s, d):
    assert m >= q >= 1 and s >= q
    if d >= m + q:
        return Q(1)
    delta = int(s >= m)

    def c(k):
        return Q(0) if k <= 0 else BASE["tick"](k, m)

    x = c(d - q - delta)
    return max(Q(7, 27), x / (1 + x), c(d - 2 * q - delta))


def controls():
    # One state above half, with denominator six throughout.
    rows = [[(0, 0, 2), (0, 1, 4)], [(0, 2, 3), (1, 3, 3)],
            [(0, 3, 3), (1, 3, 3)], [(1, 3, 6)]]
    assert FOUR["probability"]([0, 0, 0, 1], rows, 5) == Q(7, 27)
    assert FOUR["probability"]([0, 0, 0, 1], rows, 5) > Q(1, 4)

    # m=18, q=2, s=18, d=17. Deficit six, two clock blocks.
    rows = FOUR["device"]([], 12, 6, 0, 1, [0, 1, 0, 1], 0)
    word = [0] * 17 + [1, 0, 1, 0, 1] + [0] * 18
    assert len(rows) == 17
    assert FOUR["probability"](word, rows, 2) == bound(18, 2, 18, 17) == Q(8, 27)

    for m in range(1, 21):
        for q in range(1, m + 1):
            for s in {q, m, m + 1, max(q, m - 1)}:
                w = "0" * (m - 1) + "1" + ("0" * (q - 1) + "1") * 2 + "0" * s
                N = m + 2 * q + int(s >= m)
                assert BASE["complexity"](w) == N
                for r in range(q):
                    block = "0" * r + "1" + "0" * (q - 1 - r)
                    assert w[m - 1 - r :].startswith(block * 3 + "0" * (r + 1))
                for d in range((2 * N + 2) // 3, m + q):
                    assert bound(m, q, s, d) <= BASE["tick"](d, N)


def check():
    controls()
    n = 0
    for w in sorted(BASE["records"](), reverse=True):
        D = BASE["complexity"](w)
        times = tuple(j for j, bit in enumerate(w, 1) if bit == "1")
        i, a, b, c, e = times
        q = e - c
        if c - b != q:
            continue
        assert b == i + 19 and a == i + 1
        s = len(w) - e
        proved = []
        for d in range(19, min(i + 1, (D + 1) // 2)):
            if BASE["audit"](d, D, times)[0] != "open":
                continue
            if d == i:
                prefix, m = BASE["c"](d - 1), 17
            else:
                prefix, m = BASE["tick"](d, i), 18
            if prefix * bound(m, q, s, d) < BASE["benchmark"](d, D)[0]:
                proved.append(d)
        print(times, proved)
        n += len(proved)
    assert n == 35
    print(n, "strict comparisons within the prefix result")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
