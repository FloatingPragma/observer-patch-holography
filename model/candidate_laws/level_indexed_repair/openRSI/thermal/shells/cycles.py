"""Replay complete payment turns and recover the net fraction from two neighbours."""

from fractions import Fraction as Q
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "warning.py"))
D = W["D"]
DIGEST = "c7a996a72bce9721a966e39d84adbac4e8f6a1ea2a7f74c4e337387d25c31d81"


def panel():
    return W["R"]["read"](HERE / "cycles.json.gz", DIGEST)


HAND = W["R"]["S"]["START"][0]
MENU = {2: 52, 3: 104, 4: 26, 317: 104, 723: 104}
# Forecast totals over 104 purchases at X=0 and the change per unit of X.
COEF = {
    19: (9984, 12),
    8: (29952, 36),
    21: (19656, 9),
    38: (29016, -9),
    23: (67392, -36),
    10: (42536, 17),
    3: (60216, -17),
    40: (22464, -12),
}


def predict(x, laps=104):
    n = {u: (a + b * x) * laps // 104 for u, (a, b) in COEF.items()}
    paid = n.copy()
    paid[3] += x * laps
    paid[10] += (1040 - x) * laps
    return n, paid


def balance():
    # Last exits form a forest ending at collector 0.
    last = {u: D[u][h - 1] for u, h in zip(D, HAND, strict=True)}
    for u in last:
        for _ in D:
            if not u:
                break
            u = last[u]
        assert not u
    for x in range(1041):
        least = 104 // gcd(104, x)
        assert least == Q(29 * x, 104).denominator
        n, paid = predict(x, least)
        for u in D:
            assert paid[u] > 0 and paid[u] % 3 == 0
            assert n[u] * 104 == least * (COEF[u][0] + x * COEF[u][1])
            assert 3 * n[u] == sum(paid[v] for v in D if u in D[v])


def infer(laps, rev):
    # Only 8 and 10, no donor book, grants, endpoint marks or fitted parameters.
    incoming = []
    sent = 0
    for u in (8, 10):
        j = list(D).index(u)
        code = 3 + W["SLOTS"][rev, u].index(3)
        book = b"".join(bytes.fromhex(words[j]) for words, _ in laps)
        incoming.append(book.count(code))
        sent += book.count(D[u].index(3))
    assert incoming[0] == incoming[1]
    issued = 3 * incoming[0]
    f = Q(issued - sent, issued)
    x = 60216 * f / (104 - 87 * f)
    assert x.denominator == 1
    return int(x), f


def verify(laps, x, start, rev):
    # The two empty visits after clearance preserve the next active side.
    opening = (start, [[0, 0]] * 8, HAND, 1, [i % 2 for i in D])
    n, paid = dict.fromkeys(D, 0), dict.fromkeys(D, 0)
    returns = []
    for i, (words, raw) in enumerate(laps, 1):
        run = W["Replay"](opening, rev, 3, x, 10, 1040 - x).finish()
        assert run.report()[0] == words
        assert run.local() == W["F"]["clip"](raw, opening[0])
        if i > 1:
            assert raw == run.raw
        for u, book in zip(D, words, strict=True):
            b = bytes.fromhex(book)
            issues = sum(b.count(k) for k in range(3))
            paid[u] += issues
            n[u] += len(b) - issues
        if i == 1:
            first = tuple(n[u] for u in (40, 8, 3))
        if all(v % 3 == 0 for v in paid.values()):
            returns.append(i)
        counts = [start[0] + n[19], start[1] + n[40]]
        opening = (
            counts,
            run.known.values(),
            run.hand.values(),
            run.lane,
            run.sides.values(),
        )
    period = 104 // gcd(104, x)
    assert returns == list(range(period, 105, period))
    assert (n, paid) == predict(x)
    return first


def sources():
    # All 16 normalizers, one positive station total per candidate.
    tables = [predict(x) for x in (0, 520, 1040)]
    slopes = {
        (j, u): Q(tables[2][j][u], tables[1][j][u]) - 1 for j in (0, 1) for u in D
    }
    a = Q(5, 13)
    for sign, site in [(1, 3), (-1, 10)]:
        assert [k for k, v in slopes.items() if sign * v > a] == [(1, site)]
        b = slopes[1, site]
        assert b == sign * Q(145, 338)
        for x in range(0, 1041):
            n, paid = predict(x)
            f = Q(paid[site] - n[site], paid[site])
            z = Q(x - 520, 520)
            assert f == Q(20, 39) * (1 + sign * z) / (1 + b * z)
            for i in D:
                t = (b - slopes[0, i]) / (2 * (sign - b))
                assert t > 0
                assert Q(n[i], tables[1][0][i]) == (1 + b * z) * (1 + 2 * t) - 2 * t * (
                    1 + sign * z
                )
        # Dimensionless endpoint release and oblique light tests.
        t19, t40 = [(b - slopes[0, i]) / (2 * (sign - b)) for i in (19, 40)]
        train = (7 + 25 * Q(11, 15) * t40 / t19) / 32
        chi = Q(2, 5) * b
        q19, q40 = [(chi - Q(2, 5) * slopes[0, i]) / (1 - chi**2) for i in (19, 40)]
        assert (1 + chi) / (1 - chi) == (Q(99, 70) if sign == 1 else Q(70, 99))
        assert sorted([t19, t40]) == [Q(15, 386), Q(275, 386)]
        assert train == (Q(193, 18) if sign == 1 else Q(1, 4))
        assert sorted([q19 * sign, q40 * sign]) == [Q(169, 9240), Q(169, 504)]


def check():
    balance()
    sources()
    records = panel()
    assert [key for key, *_ in records] == [
        [r, 0, 0, 0, 113, 118] for r in (False, True)
    ]
    for key, *rows in records:
        first = []
        fraction = {}
        for expected, (grant, start, *laps) in zip(MENU, rows, strict=True):
            assert len(laps) == 104 and start == [121, 122]
            x, f = infer(laps, key[0])
            assert x == expected and grant == [3, x, 10, 1040 - x]
            assert f == Q(104 * x, 60216 + 87 * x)
            fraction[x] = f
            first.append(verify(laps, x, start, key[0]))
        middle = Q(20, 39)
        assert (middle - fraction[317]) / (fraction[723] - middle) == Q(41039, 29265)
        assert first[:3] == [(216, 287, 578), (216, 287, 577), (216, 288, 578)]
        # Rank exactly two. All rows affine in X, both signs present.
        assert COEF[40][1] < 0 < COEF[8][1]
        print("reverse", key[0], "first returns", MENU, "all five forecasts passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
