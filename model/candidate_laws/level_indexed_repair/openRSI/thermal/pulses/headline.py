"""Check pulse frequencies with integer bounds on all Fourier powers."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import sqrt
from runpy import run_path
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "rate_transfer.py"))
S = R["S"]
D = S["DOORS"]
SCALE = 10**14


def atan_bounds(k):
    a = sum(F((-1) ** j, (2 * j + 1) * k ** (2 * j + 1)) for j in range(20))
    return a, a + F(1, 41 * k**41)


@cache
def cosines(n):
    # Machin's identity and the alternating series fix the truncated pi used below.
    lo, hi = atan_bounds(5)
    u, v = atan_bounds(239)
    pi = F(3141592653589793238, 10**18)
    assert pi < 16 * lo - 4 * v < 16 * hi - 4 * u < pi + F(1, 10**18)
    first = []
    for j in range(n // 2 + 1):
        x = 2 * pi * j / n
        term = F(1)
        value = term
        for k in range(1, 21):
            term *= -x * x / ((2 * k) * (2 * k - 1))
            value += term
        assert abs(term) * x * x / (41 * 42) < F(1, 10**18)
        first.append(value * SCALE // 1)
    # Angle and series errors plus rounding cost less than two units.
    return [first[min(j, n - j)] for j in range(n)]


def estimate(arr, m):
    n = len(arr)
    pos = [j for j, b in enumerate(arr) if b]
    assert len(pos) == m and 0 < m < n / 2
    lag = Counter((j - k) % n for j in pos for k in pos)
    cos = cosines(n)
    power = {
        r: sum(w * cos[r * d % n] for d, w in lag.items()) for r in range(1, n // 2 + 1)
    }
    winner, second = sorted(power, key=power.get, reverse=True)[:2]
    assert power[winner] - power[second] > 4 * m * m
    assert abs(16 * power[m] - SCALE * m * m) > 32 * m * m
    ok = winner == m and 16 * power[m] > SCALE * m * m
    primitive = next(
        j for j in range(1, n + 1) if n % j == 0 and arr[j:] + arr[:j] == arr
    )

    def height(k):
        return sqrt(max(0, power[k]) / (SCALE * m * m))

    return ok, winner, height(m), height(winner) - height(second), primitive


def enclosures(transfers, balanced):
    '''Use just the two contact lists, no relative clock origin or rate.'''
    # i at 21 precedes j at 38. h at 38 precedes k at 21.
    spans = {
        (k - i, h - j): (i, j, k, h)
        for i, j in transfers[0]
        for h, k in transfers[1]
    }
    if balanced:
        # One strict enclosure each way, with equal numbers of gaps.
        a, b = (1, 1), (-2, -2)
    else:
        # Each single gap must somewhere contain at least two of the other.
        a, b = (1, 2), (-2, -1)
    assert a in spans and b in spans


def compare(key, case):
    rev, _, _, cmd, _, _ = key
    program, grouped, hands, words = case
    grants = program * (1040 // len(program))
    if grouped:
        grants.sort()
    hand = dict(zip(D, S["START"][cmd], strict=True))
    books = {u: bytearray() for u in D}
    for u in grants:
        for v, word in S["pay"](hand, u, rev).items():
            books[v].extend(word)
    assert [w.hex() for w in books.values()] == words
    assert list(hand.values()) == hands == list(S["START"][cmd])

    def clock(u):
        return sum(x >= 3 for x in books[u])

    # Forecast from two endpoint clocks before opening the middle books.
    a, b = clock(19), clock(40)
    assert (a, b) == {208: (120, 192), 520: (156, 156), 832: (192, 120)}[
        grants.count(3)
    ]
    c, d = F(9 * a + 3 * b, 8), F(3 * a + 9 * b, 8)
    pair = []
    transfers = []
    for sender, receiver, pulses, n in [(21, 38, c / 3, d), (38, 21, d / 3, c)]:
        assert pulses.denominator == n.denominator == 1
        code = D[sender].index(receiver)
        out = books[sender]
        assert all(k >= 3 for k in out[::2]) and all(k < 3 for k in out[1::2])
        assert len(out) == 2 * clock(sender)
        launches = [j for j, k in enumerate(out[1::2], 1) if k == code]
        assert launches == list(range(launches[0], clock(sender) + 1, 3))
        assert len(launches) == pulses and clock(sender) == 3 * pulses
        arr = [
            S["SLOTS"][rev, receiver][k - 3] == sender
            for k in books[receiver]
            if k >= 3
        ]
        assert len(arr) == n
        y = [j for j, present in enumerate(arr, 1) if present]
        transfers.append(list(zip(launches, y, strict=True)))
        if not grouped and n == 207:
            # Keep each dispatch inside the observed sender clock.
            assert launches[-2] < clock(sender)
            assert any(z - y[i] == 1 for i, z in enumerate(y[1:-1]))
            assert any(z - y[i] == 6 for i, z in enumerate(y[2:-1]))
        pair.append(estimate(arr, int(pulses)))
    enclosures(transfers, not grouped and len(program) == 2)
    if not grouped and cmd == 0 and program == [3, 10, 10, 10, 10]:
        assert {(203, 256), (44, 55)}.issubset(transfers[0])
        assert {(258, 204), (54, 42)}.issubset(transfers[1])
    return pair


def check():
    rows = R["read"](
        HERE / "records.json.gz",
        "196386d8e023be701743cd8c8db9069e82018f66969e969b2826a74fbf356363",
    )
    assert [r[0] for r in rows] == [
        [rev, 0, 0, c, 113, 118] for rev in (False, True) for c in (0, 1)
    ]
    programs = json.loads((HERE / "PREREG.json").read_bytes())["programs"]
    all_runs = {False: [], True: []}
    for key, *jobs in rows:
        assert [(p, g) for p, g, _, _ in jobs] == [
            (p, g) for p in programs for g in (False, True)
        ]
        for case in jobs:
            p, g = case[:2]
            pair = compare(key, case)
            all_runs[g].extend(pair)
            if not key[0]:
                print(key[3], p, g, [(k, round(a, 6), r) for ok, k, a, b, r in pair])
    for g, tests in all_runs.items():
        assert tests[:12] == tests[12:]
        print(
            "grouped",
            g,
            "passes",
            sum(t[0] for t in tests),
            "/",
            len(tests),
            "min height",
            min(t[2] for t in tests),
            "min lead",
            min(t[3] for t in tests),
        )
        assert sum(t[0] for t in tests) == (6 if g else 24)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
