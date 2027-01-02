"""A fixed-volume ceiling at A2 predicts the sixth work contrast on D2."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "calls.py"))
A = C["A"]
M = C["M"]
FIVE = ((0, 1), (0, 2), (0, 3), (1, 2), (2, 3))


def archive(name, module):
    data = decompress((HERE / name).read_bytes())
    assert sha256(data).hexdigest() == module["DIGEST"]
    return json.loads(data)


def evidence():
    assert C["ARMS"] == (96, 38, 0)
    assert A["BUYERS"] == (33, 96, 38, 0, 1, 37, 7)
    both = []
    for (books, peers, first, _), raw, calls in zip(
        C["SRC"]["captures"](),
        archive("advance.gz", A),
        archive("calls.gz", C),
        strict=True,
    ):
        cases = M["trials"](books, peers, first, raw, A["BUYERS"], A["orders"])
        start = {
            u: (first[u] + sum(w.count(i) for i in range(3))) % 3
            for u, w in books.items()
        }
        tables, purchases = {}, {}
        for name, periods, row in zip(C["NAMES"], C["PERIODS"], calls, strict=True):
            if name in ("A", "D", "B", "C"):
                continue
            words = C["read"](name, periods, start, peers, row)
            cnt = C["totals"](words)
            tables[name] = {ij: F(v, sum(cnt.values())) for ij, v in cnt.items()}
        for name, k in (("A2", 0), ("D2", 3)):
            purchases[name] = []
            for grant, _, turns in cases[4 * k : 4 * k + 4]:
                assert tuple(map(F, grant[4:], turns[4:])) == A["RATES"][k]
                purchases[name].append((grant[:4], turns[:4]))
        both.append((tables, purchases))
    assert len(both) == 2 and both[0] == both[1]
    return both[0]


def distance(rows, i, j):
    system = [list(g) + [turns[i] - turns[j]] for g, turns in rows]
    column = [x for (x,) in A["WORK"]["solve"](system, 4)]
    return column[i] - column[j]


def counts(table):
    assert sum(table.values()) == 1
    return tuple(
        sum(n for (_, y), n in table.items() if y.bit_count() == i) for i in range(3)
    )


def survey(table, rows):
    assert len(table) == 12 and min(table.values()) > 0
    for (j, y), n in table.items():
        assert not j & y
        assert all(table.get((i, y), 0) == (0 if i & y else n) for i in M["BITS"])
    m0, m1, v = counts(table)
    assert v == F(1, 5)
    b, a, c, d, e = [distance(rows, i, j) for i, j in FIVE]
    t = b + a + c
    assert t == 1 + m1 + 2 * v and F(5, 3) < t < 2
    x, y = (a + b - d) / 2, (a + c - e) / 2
    assert min(b, a, c, a * b - x * x, a * c - y * y) > 0
    value = (a * b - x * x) * (a * c - y * y) - a * v
    delta = F(isqrt(value.numerator), isqrt(value.denominator))
    assert delta > 0 and delta**2 == value
    result = []
    for z in ((x * y + delta) / a, (x * y - delta) / a):
        assert a * b * c + 2 * x * y * z - a * z * z - b * y * y - c * x * x == v
        q = a * b + a * c + b * c - x * x - y * y - z * z
        length = b + c - 2 * z
        assert 1 < q < F(6, 5) and length > 0
        result.append((q, length, z))
    plus, minus = result
    assert plus[0] < minus[0] and plus[2] > 0 > minus[2]
    return m0, t, plus, minus


def check():
    tables, buys = evidence()
    mA, tA, aplus, aminus = survey(tables["A2"], buys["A2"])
    mD, tD, dplus, dminus = survey(tables["D2"], buys["D2"])
    # At fixed triple frequency, H_D2 - H_A2 = (mD - mA) ln(3/2).
    assert mD - mA == tA - tD == F(2148999, 37907895035) > 0
    gain = (mD - mA) * A["WORK"]["log_bounds"](F(3, 2))[0]
    assert gain > F(2298, 10**8)
    # Cofactor integral bound in HULL. Area_Q > 9/4 and Area_T/Area_Q < 11/100.
    assert F(314, 200) * F(158, 100) * F(32, 35) > F(9, 4)
    assert F(158, 100) ** 2 < F(5, 2)
    assert F(6, 5) / 100 < F(11, 100) ** 2
    for q, _, _ in (aplus, aminus):
        assert F(9, 4) * (dminus[0] - q - F(11, 100) * (tA - tD)) > F(18, 100000)
        assert dplus[0] < q
    print("H_D2 - H_A2 in units of ln(3/2)", mD - mA)
    print("D acute and obtuse, Q, squared range, cross", dplus, dminus)
    assert dplus[1:] == (F(1132804, 1292065), F(49210, 258413))
    assert dminus[1:] == (
        F(1529619337956, 1065874809035),
        -F(18917265710, 213174961807),
    )
    # A control with unchanged triple frequency and the same branch prices.
    s = F(525844, 6707109415)
    for sign, left, right in ((1, "Dp", "Dm3"), (-1, "Dm", "Dp3")):
        blend = {
            k: (2244 * tables[left][k] + 2947 * tables[right][k]) / 5191
            for k in tables["D2"]
        }
        m0, m1, v = counts(blend)
        assert v == F(1, 5) and 1 + m1 + 2 * v - tD == sign * s
        assert mD - m0 == sign * s
    # The 96-0 contrast has not been used above.
    held = distance(buys["D2"], 1, 3)
    assert held == dplus[1] < 1 < dminus[1]
    # Only now verify the work-curve hypothesis on the full panels.
    for rows in buys.values():
        b, a, c, d, e = (distance(rows, i, j) for i, j in FIVE)
        x, y = (a + b - d) / 2, (a + c - e) / 2
        z = (b + c - distance(rows, 1, 3)) / 2
        assert z == 1 - b - x == 1 - c - y and x + a + y == 1
    print("D held work contrast", held, "trace control", s)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
