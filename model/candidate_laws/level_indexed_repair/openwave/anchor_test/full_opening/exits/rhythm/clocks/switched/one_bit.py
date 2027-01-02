"""Check the finite accuracy bound and the one-bit positive prices exactly."""

from fractions import Fraction as F
from itertools import permutations
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "crossing.py"))
R = C["R"]
EXPECTED = (
    (232, 216, 176, 142),
    (234, 222, 180, 138),
    (235, 225, 180, 145),
    (240, 240, 240, 0),
)


def read(slots, pages, at36=False):
    h, n, a, b = (
        (123, 115, 366, 360) if at36 else (240, *R["measure"](slots, pages)[:3])
    )
    p, q = a // 3, b // 3
    win = C["windows"](slots, pages)
    assert len(win) >= 24 + 2 * p
    assert win[24 : 24 + p] == win[24 + p : 24 + 2 * p]
    words = [
        b"".join(u for u, _ in win[24 + k * p : 24 + (k + 1) * p]) for k in range(2)
    ]
    assert words[0] == words[1]
    word = words[0]
    assert win[23][0][-1] == word[-1]
    other = b"".join(v for _, v in win[24 : 24 + p])
    assert 3 * p == a and 3 * q == b
    for u, w, r, contacts in [
        (11, word, p, {0: h, 14: h, 18: q}),
        (18, other, q, {17: h, 31: n, 11: p}),
    ]:
        assert [w.count(248 + k) for k in range(3)] == [r] * 3
        assert {v: w.count(251 + k) for k, v in enumerate(slots[u])} == contacts
    last = word[-1]
    pair = [0, 0]
    for action in word:
        if last < 251 and action in (249, 250):
            assert last == action - 1
            pair[action - 249] += 1
        last = action
    return p, q, *pair


def det(M):
    total = 0
    for perm in permutations(range(4)):
        case = 1
        for i, j in enumerate(perm):
            case *= M[i][j] * (-1) ** sum(k > j for k in perm[:i])
        total += case
    return total


def coeff(column, target):
    new = [list(r) for r in EXPECTED]
    for row, value in zip(new, target, strict=True):
        row[column] = value
    return F(det(new), det(EXPECTED))


def root(p, q):
    den = 10**12
    t = isqrt(p * den * den // q)
    assert t * t * q <= p * den * den < (t + 1) ** 2 * q
    return F(t, den), F(t + 1, den)


def within_copy(slots, pages, flip, bounds):
    """A25, B26, A26. Charge the initial posting and exclude the final one."""
    half = F(1, 2)
    for u, v in ((11, 18), (18, 11)):
        word = bytes.fromhex(pages[str(u)])
        issue = 248 + R["D"][u].index(v)
        receive = 251 + slots[u].index(v)
        a, b = (issue, receive) if u == 11 else (receive, issue)
        payments = [i for i, z in enumerate(word) if z == a]
        returns = [i for i, z in enumerate(word) if z == b]
        i, j, k = payments[24], returns[25], payments[25]
        if u == 11:
            assert (i + 1, j + 1, k + 1) == (
                (150, 151, 156) if flip else (150, 153, 156)
            )
        else:
            assert (i + 1, j + 1, k + 1) == (
                (151, 153, 157) if flip else (149, 153, 155)
            )

        def duration(start, stop, side):
            A, B, C, D = (interval[side] for interval in bounds)
            total = F(0)
            for t in range(start, stop):
                z = word[t]
                total += half
                if u == 18:
                    total += int(z == receive)
                else:
                    total += B * int(z == receive)
                    if z < 251:
                        total += A / 3 - 1
                        if word[t - 1] < 251 and z in (249, 250):
                            total += C if z == 249 else D
            return total

        if u == 11:
            assert duration(i, j, 1) < duration(j, k, 0)
        else:
            assert (duration(i, j, 0), duration(j, k, 1)) == (
                (2, 2) if flip else (3, 1)
            )
        print("Priority", flip, "at", u, "posting cuts", i + 1, j + 1, k + 1)


def verify():
    for flip, cold, panel in R["archive"]():
        slots, _, _ = R["X"]["initial"](1744, flip, cold)
        assert [x for x, _ in panel] == [15, 35, 28, 31]
        assert tuple(read(slots, pages) for x, pages in panel) == EXPECTED

    assert det(EXPECTED) == -172800
    brackets = [root(p, q) for p, q, _, _ in EXPECTED]
    gap = F(134, 10**9)
    # Minimize the cross ratio of four descending readings within their bounds.
    (a, b, c, d) = [
        pair[i % 2] * (1 + (2 * (i % 2) - 1) * gap) for i, pair in enumerate(brackets)
    ]
    assert a > b > c > d
    assert all(
        brackets[i][0] * (1 - gap) > brackets[i + 1][1] * (1 + gap) for i in range(3)
    )
    assert 9 * (a - b) * (c - d) > 5 * (a - c) * (b - d)
    target = [
        (p + 3 * q) * L for (p, q, _, _), (L, U) in zip(EXPECTED, brackets, strict=True)
    ]
    bounds = []
    for i, (low, high) in enumerate(
        (("3", "3.001"), ("0.998", "0.999"), ("0.001", "0.002"), ("0.0004", "0.0006"))
    ):
        v = coeff(i, target)
        err = sum(
            abs(coeff(i, [F(int(k == j)) for j in range(4)])) * (p + 3 * q) * (U - L)
            for k, ((p, q, _, _), (L, U)) in enumerate(
                zip(EXPECTED, brackets, strict=True)
            )
        )
        assert F(low) < v - err <= v + err < F(high)
        bounds.append((v - err, v + err))
        print("ABCD"[i], low, high)
    for (flip, cold, panel), (other, _, new) in zip(
        R["archive"](), C["archive"](), strict=True
    ):
        assert flip is other
        slots, h, lane = R["X"]["initial"](1744, flip, cold)
        within_copy(slots, dict(panel)[31], flip, bounds)
        C["replay"](slots, h, lane, 36, 2199, new, 1466)
        fund = R["RING"] | {31}
        slow = R["replay"](h, slots, lane, fund, R["interior"](fund), slow=True)
        for row, expected, low, high in [
            (read(slots, new, True), (122, 120, 92, 75), 1008283, 1008285),
            (read(slots, slow), (225, 195, 165, 135), 1074106, 1074108),
        ]:
            assert row == expected
            p, q, _, _ = row
            L, U = [
                sum(t * y[i] for t, y in zip(row, bounds, strict=True)) / (p + 3 * q)
                for i in [0, 1]
            ]
            assert F(low, 10**6) < L <= U < F(high, 10**6) < root(p, q)[0]
            if p == 122:
                assert root(p, q)[0] > F(1008298, 10**6)
            print("Outside the fit", row, low, high, "in millionths")
    print(
        "One bit fits four ratios. Fixed signed contact prices fail within 134 parts per billion."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
