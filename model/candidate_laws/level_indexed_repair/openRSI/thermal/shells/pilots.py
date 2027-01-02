"""Exact delay test for two equal histories through receipt 93 on opening 1486."""

from bisect import bisect_left, bisect_right
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FR = run_path(str(HERE / "fronts.py"))
N = 93
LOW = F(1002019044, 10**9)
HIGH = F(1002019045, 10**9)
Q = F(15, 11)


def histories():
    common = None
    priorities = []
    for key, *rows in FR["read"]():
        if key[3]:
            continue
        priorities.append(key[0])
        seen = []
        for index in (3, 7):
            (a, x, b, y), start, (words, marks), *_ = rows[index]
            assert (a, x, b, y) == (3, 104 * index, 10, 1040 - 104 * index)
            seen.append(
                (
                    start,
                    [m[:N] for m in marks],
                    [bytes.fromhex(words[j])[: 2 * N] for j in (0, 7)],
                )
            )
            assert seen[0] == seen[-1]
            raw = FR["clip"](marks, start)
            FR["audit"](words, key[0], raw)
            f = [m[:N] for m in raw]
            assert [len(m) for m in raw] == ([132, 180] if index == 3 else [180, 132])
            assert all(len(m) == N and max(m) < N for m in f)
            if common is None:
                common = f
            assert f == common
    assert priorities == [False, True]
    return common


def paths(f):
    # Arrival status in two paths of alternating receipt cuts.
    for heard, at_b, at_a in [
        (True, [1 + 3 * i for i in range(31)] + [93], [2 + 3 * i for i in range(31)]),
        (
            False,
            [1] + [3 * i - 1 for i in range(1, 32)] + [93],
            [1] + [3 * i for i in range(1, 32)],
        ),
    ]:
        assert len(at_b) == len(at_a) + 1
        for j, i in enumerate(at_a):
            assert (f[0][i - 1] >= at_b[j]) == heard
            assert (f[1][at_b[j + 1] - 1] >= i) == heard
    # The first acknowledgement can carry a later version.
    i = 1
    for j in range(62):
        i = bisect_left(f[j % 2], i) + 1
        assert 1 <= i <= N
    assert i == 93 and f[0][0] == f[1][0] == 0


def schedule(q):
    a, b = {}, {}
    u = (q + 1) * sum(q**i for i in range(16))
    v = q**16 * (q**15 + (q + 1) * sum(q**i for i in range(15)))
    d = (u + v) / 2
    a[47] = b[47] = 0
    b[46] = -u
    for i in range(14, -1, -1):
        a[2 + 3 * i] = b[4 + 3 * i] - u
        b[1 + 3 * i] = q * a[2 + 3 * i] - u
    for i in range(15, -1, -1):
        a[3 * i if i else 1] = (b[3 * i + 2] - v) / q
        if i:
            b[3 * i - 1] = a[3 * i] - v
        else:
            assert b[1] == a[1] - v
    for i in range(1, 16):
        a[3 * i + 1] = a[3 * i]
    for i in range(1, 47):
        a[94 - i] = -a[i]
    for i in range(1, 16):
        b[94 - 3 * i] = -b[1 + 3 * i]
        b[95 - 3 * i] = -b[3 * i - 1]
    b[93] = -b[1]
    for i in range(1, 31):
        b[3 * i] = b[3 * i + (-1) ** (i + 1)]
    return a, b, d, u, v


def gaps(q, obs):
    a, b, _, u, v = schedule(q)
    for m in (1, q):
        times = [{i: x * m for i, x in a.items()}, b]
        for s in (0, 1):
            t = times[s]
            for i, j in enumerate(obs[s], 1):
                if i > 1:
                    yield t[i] - t[i - 1]
                if j:
                    yield t[i] - times[1 - s][j] - u
                if j < 93:
                    yield times[1 - s][j + 1] + v - t[i]


def coefficients():
    # D! times the coefficients of x^k in the successive Newton basis polynomials.
    base = [1]
    for j in range(33):
        yield [u * (factorial(32) // factorial(j)) for u in base]
        base = [x - j * y for x, y in zip([0] + base, base + [0], strict=True)]


def certify(obs):
    basis = list(coefficients())
    raw = [list(gaps(F(i), obs)) for i in range(1, 34)]
    assert all(x.denominator == 1 for row in raw for x in row)
    raw = [list(map(int, row)) for row in raw]
    for w in set(zip(*raw, strict=True)):
        diffs = list(w)
        c = [0] * 33
        for row in basis:
            for i, b in enumerate(row):
                c[i] += b * diffs[0]
            diffs = [b - a for a, b in zip(diffs, diffs[1:])]
        lo = (
            sum(min(0, c[i]) * 101**i * 50000 ** (32 - i) for i in range(1, 33))
            + c[0] * 50000**32
        )
        assert lo >= 0
    print(len(raw[0]), "polynomial inequalities certified")


def margins(f):
    for q in (F(1), LOW, HIGH, Q):
        a, b, d, u, v = schedule(q)
        if q >= HIGH:
            assert u < v
            continue
        assert u > v
        # Strictly separate even duplicate dates in proper units.
        step = (u - v) / (8 * N * q)
        for rate in (1, q):
            times = [
                [rate * (a[i] + i * step) for i in range(1, N + 1)],
                [b[i] + i * step for i in range(1, N + 1)],
            ]
            for s, t in enumerate(times):
                assert all(x < y for x, y in zip(t, t[1:]))
                assert [bisect_right(times[1 - s], x - d) for x in t] == f[s]
    assert HIGH < F(50101, 50000)


def eight(f):
    assert f[0][:8] == [0, 1, 1, 1, 4, 4, 4, 7]
    assert f[1][:8] == [0, 0, 2, 2, 2, 2, 5, 5]
    a = (0, 25, 89, 90, 152, 177, 178)
    b = (0, 90, 149, 150, 210, 211, 299)
    for m, p, r in ((1, 1, 123), (Q, 34, 91)):
        assert [sum(y + p <= m * x for y in b) for x in a] == f[0][:7]
        assert [sum(m * x + r <= y for x in a) for y in b] == f[1][:7]
    assert (
        Q - 1 / Q == F(104, 165) > F(671, 2460) == (1 - Q + 1 / Q) / (2 * Q**2 - Q - 1)
    )


def echoes(f):
    q = Q
    assert [r[-1] for r in f] == [91, 92]
    i = 1
    for j in range(31):
        a = bisect_left(f[0], i) + 1
        i = bisect_left(f[1], a) + 1
        assert a == 2 + 3 * j and i == 3 + 3 * j + j % 2
    assert 7 * (q - 1) * q**11 / 2 > F(3858, 100)
    u, v = [], []
    for j in range(16):
        d = 2 * (q ** (15 - j) - 1)
        u.extend((1, 1 + d))
        v.extend((1 + d, 1))
    for w in (u, v):
        w.extend(w[:30][::-1])
        assert len(w) == 62
        assert max(w) == 2 * q**15 - 1 > F(20865, 100)
    for j in range(61):
        assert sum(u[j : j + 2]) == q ** (j % 2) * sum(v[j : j + 2])
    s = sum(q**i for i in range(1, 16))
    assert sum(u) == sum(v) == 2 + 4 * s
    assert 2 + 2 * s > F(78071, 100)
    gamma = F(3, 8)
    assert gamma**2 + F(1, 6) < (1 - gamma) ** 2 * (q * q - 1)
    assert F(78071, 100) * gamma * FR["log_lower"](q) > F(908, 10)
    assert (q - 1) * s > 1
    assert (q - 1) * (1 + s) / q == q**15 - 1 / q > F(10409, 100)


def matching():
    # Limit and strict rational witness for the 31 start/arrival comparisons.
    q = Q
    k = q + (q - 1) * sum(q**j for j in range(2, 15, 2))
    assert k == (q**16 + q) / (q + 1)
    assert F(52284, 1000) ** 2 * q < k * k
    root = F(116774841624, 10**11)
    assert root**2 < q < (root + F(1, 10**11)) ** 2
    delta = F(1, 10**10)
    minus, plus = [F(1)], [k]
    d = q - k
    for j in range(1, 31):
        lo, hi = (F(1), root) if j % 2 == 0 else (F(0), F(0))
        prev = d
        d = max(prev / q + (q - 1) * lo, q * prev + (q - 1) * hi) + delta
        b = (d - prev) / (q - 1)
        x = max(lo, (d + hi) / q)
        y = q * x - d
        step = min(b - x, (b - y) / q) / 2 if j % 2 else 0
        x += step
        y += q * step
        assert 0 < x < b and 0 < y < b
        gap = b - x + minus[-1]
        assert gap > minus[-1] and q * gap == b - y + plus[-1] > plus[-1]
        minus.append(x)
        plus.append(y)
    c = max(max(w[::2]) / min(w[::2]) for w in (minus, plus))
    assert k * k < q * c * c and c < F(52285, 1000)
    print("Spread on 16 matched intake groups between 52.284 and 52.285 (reduced test)")


def check():
    f = histories()
    paths(f)
    eight(f)
    echoes(f)
    matching()
    certify(f)
    margins(f)
    print("Direct threshold strictly between", LOW, HIGH)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
