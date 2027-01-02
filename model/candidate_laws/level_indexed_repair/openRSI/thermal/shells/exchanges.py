"""Check the direct exchanges and two timing certificates. See EXCHANGES.md."""

from fractions import Fraction as F
from itertools import combinations
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).parent
FR = run_path(str(HERE / "fronts.py"))
PAST = run_path(str(HERE.parent / "past_93.py"))
N = (0, 15, 30, 46, 62, 62, 62, 46, 30, 15, 0)
GAPS = 2 * max(N) - 1
DIM = 2 * GAPS + 3 * 9
SCALE = 10**24
UNIT = 10**6


def indices(past, sender, peer, n):
    # The successive local events used for the two legs of each exchange.
    signals = [(i, b) for i, b in enumerate(past[sender], 1) if abs(b) == peer]
    signs = [-peer, peer] if sender == 21 else [peer, -peer]
    assert [b for i, b in signals[: 2 * n]] == signs * n
    return [i for i, b in signals[: 2 * n]]


def recorded():
    priorities = []
    for key, *rows in FR["read"]():
        if key[3]:
            continue
        rev = key[0]
        assert key == [rev, 0, 0, 0, 113, 118]
        priorities.append(rev)
        words = []
        for j, (params, start, (w, raw), *_) in enumerate(rows):
            assert params == [3, 104 * j, 10, 1040 - 104 * j]
            FR["audit"](w, rev, FR["clip"](raw, start))
            books = PAST["decode"](w, rev)
            assert [sum(k > 0 for k in books[u]) for u in (21, 38)] == [
                9 * (21 + j),
                9 * (31 - j),
            ]
            words.append(w)
        assert len(words) == 11
        for i, j in combinations(range(1, 10), 2):
            past = PAST["common_past"](words[i], words[j], rev)
            n = min(N[i], N[j])
            first = indices(past, 21, 38, n)
            second = indices(past, 38, 21, n)
            assert first[:4] == [4, 5, 10, 11]
            assert second[:4] == ([4, 6, 10, 12] if rev else [3, 6, 9, 12])
            if (i, j) == (3, 7):
                assert first[-1] == 275 and second[-1] == 276
        p = PAST["common_past"](words[0], words[10], rev)
        assert not p[21] and not p[38]
    assert priorities == [False, True]


def pair(n, q):
    """Sharp limiting schedule. Touching dates here are limits only."""
    m = n // 2
    spread = (2 * q**m if n % 2 else (1 + q) * q ** (m - 1)) - 1
    right = []
    s = F(0) if n % 2 else F(1)
    for _ in range(m):
        if n % 2 or right:
            s = q * s + 2
        right.append(s)
    dates = [-t for t in reversed(right)] + ([F(0)] if n % 2 else []) + right
    send = [min(t, q * t) - 1 for t in dates]
    receive = [max(t, q * t) + 1 for t in dates]
    assert receive[:-1] == send[1:]
    for rate in (F(1), q):
        for legs in (
            [rate * t - u for t, u in zip(dates, send, strict=True)],
            [v - rate * t for t, v in zip(dates, receive, strict=True)],
        ):
            assert min(legs) == 1 and max(legs) == spread
    return spread


def rows(j, i, kind, cap):
    """Lower and upper coefficients, scaled by UNIT*SCALE.

    Kinds 0 and 1 check the min and max outward. 2 and 3 check the return.
    """
    assert 1 <= j <= 9 and 0 <= i < N[j] and kind in range(4)
    g = isqrt((21 + j) * SCALE**2 // (31 - j))
    assert g * g * (31 - j) <= (21 + j) * SCALE**2 < (g + 1) ** 2 * (31 - j)
    offset = 2 * GAPS + 3 * (j - 1)
    sign = 1 if kind in (0, 3) else -1
    n = 2 * i + (kind // 2)
    one = UNIT * SCALE
    row = [0] * DIM
    row[offset] = sign * one
    row[offset + 1 + kind // 2] = cap * SCALE if kind % 2 else -one
    row[:n] = [-sign * one] * n
    row[GAPS : GAPS + n] = [sign * UNIT * g - (UNIT if sign < 0 else 0)] * n
    upper = row.copy()
    upper[GAPS : GAPS + n] = [v + UNIT for v in row[GAPS : GAPS + n]]
    return row, upper


def check():
    recorded()
    for j, floor in enumerate((1653, 5703, 6336, 1993), 1):
        bound = pair(N[j], F(31 - j, 21 + j))
        print(104 * j, 104 * (10 - j), N[j], float(bound))
        assert floor < 100 * bound < floor + 1

    data = json.loads((HERE / "exchange_bounds.json").read_text())
    total = [0] * DIM
    for j, i, k, w in data["weights"]:
        assert isinstance(w, int) and w > 0
        _, row = rows(j, i, k, 162071101)
        total = [a + w * b for a, b in zip(total, row, strict=True)]
    assert max(total) < 0
    print("All", DIM, "weighted coefficients strictly negative.")

    x = data["schedule"]
    assert len(x) == DIM and all(isinstance(v, int) and v > 0 for v in x)
    tests = 0
    for j in range(1, 10):
        for i in range(N[j]):
            for k in range(4):
                row, _ = rows(j, i, k, 162071102)
                assert sum(a * b for a, b in zip(x, row, strict=True)) > 0
                tests += 1
    print(tests, "strict bounds on the schedule.")

    # Equal-rate control, all nine exposures and all rounds.
    for i in range(max(N)):
        a, b, s, t = 4 * i, 4 * i + 3, 4 * i + 1, 4 * i + 2
        assert a < s < t < b < 4 * (i + 1) and s - a == b - t == 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
