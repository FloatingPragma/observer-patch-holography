"""Check W's extended questions, six spectral zeros and the seven-date bound."""

from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import combinations, groupby, product
import json
from pathlib import Path
from runpy import run_path

SIX = run_path(str(Path(__file__).with_name("six_gaps.py")))
PI_LOW, PI_HIGH = Q(314, 100), Q(355, 113)
EDGE = Q(30015, 100000)
EXCESS = Q(1, 1000)


def company(suffix, limit):
    """Group complete intakes at W, using no payer or prior contact index."""
    bits = []
    for incoming, group in groupby(enumerate(suffix), lambda pair: pair[1] >= 251):
        if incoming:
            items = list(group)
            assert suffix[items[-1][0] + 1] < 251
            bits.extend([int(len(items) > 1)] * len(items))
            if len(bits) >= limit:
                return tuple(bits[:limit])
    raise AssertionError("Missing a closing issue or requested receipt")


def records():
    free, pulse = {}, {}
    for name, expected in SIX["ARCHIVES"].items():
        raw = decompress((SIX["RELEASE"] / name / "books.json.gz").read_bytes())
        assert sha256(raw).hexdigest() == expected
        table, rows = json.loads(raw)
        for priority, n, bid, t, dose, mark, prep, books in rows:
            if bid not in SIX["BIDS"] or dose not in (0, 3):
                continue
            key = priority, n, bid
            setup = tuple(table[j] for j in prep)
            w = bytes.fromhex(table[books[35]])
            if dose == 0:
                assert t == 0 and key not in free
                free[key] = setup, w
            else:
                assert mark == 2 * t - 1 and (key, t) not in pulse
                pulse[key, t] = setup, w

    assert set(free) == set(product((False, True), (96, 102), SIX["BIDS"]))
    assert set(pulse) == set(product(free, range(25, 43)))
    short_pairs, long_pairs = 0, 0
    for key, (setup, reference) in free.items():
        _, n, bid = key
        assert len(reference) >= 84
        assert all((x >= 251) == (i % 2 == 0) for i, x in enumerate(reference[:84]))
        short, late = {}, {}
        for t in range(25, 43):
            initial, w = pulse[key, t]
            cut = 2 * t - 1
            assert initial == setup and w[:cut] == reference[:cut] and w[cut] < 251
            flags = company(w[cut:], n - 34 if t <= 36 else 5)
            short[t] = flags[1]
            if t <= 36:
                late[t] = flags
        for i, j in combinations(range(25, 37), 2):
            early = any(short[i + d] != short[j + d] for d in range(6))
            if j - i == 6:
                assert not early
                number = n - i - (9 if bid in (7, 20) else 13)
                assert n - 43 <= number <= n - 34
                assert late[i][number - 1] != late[j][number - 1]
                long_pairs += 1
            else:
                assert early
                short_pairs += 1

    assert (short_pairs, long_pairs) == (48 * 60, 48 * 6)
    print("Free records", len(free), "interventions", len(pulse))
    print("Pairs at W separated by early or late bits", short_pairs, long_pairs)


# Each row a,b,c,d adds (c sin(ax+by) + d cos(ax+by))/100 to x.
ROWS = (
    (1, -1, 288, 101),
    (1, 1, -8, 97),
    (2, 0, 26, 32),
    (2, -2, 54, 28),
    (3, -3, 30, 46),
    (3, -1, -11, 36),
)
UNIT = 10**11


def circles():
    # Unit complex multiplier exp(i*2 atan(1/2000)).
    a, b, z = 3999999, 4000, 4000001
    assert a * a + b * b == z * z and a == 2000**2 - 1 and z == a + 2 and b == 2 * 2000
    # Angle error <= 2/(3*2000^3) and rounding error <2/UNIT per step.
    assert 36000 * (Q(2, 3 * 2000**3) + Q(2, UNIT)) < Q(1, 100000)
    c, s = UNIT, 0
    trig = [(s, c)]
    for _ in range(36000):
        c, s = (a * c - b * s) // z, (b * c + a * s) // z
        trig.append((s, c))
    return trig


def sector():
    def bound(p, q):
        return Q(
            sum(abs(a) ** p * abs(b) ** q * (abs(c) + abs(d)) for a, b, c, d in ROWS),
            100,
        )

    assert bound(0, 0) < 8 and bound(0, 1) < 10
    assert bound(2, 0) < 22 and bound(1, 1) < 17 and bound(0, 2) < 16
    dx, dy = Q(50, 1000), Q(16, 1000)
    interpolation = (22 * dx**2 + 34 * dx * dy + 16 * dy**2) / 8
    assert interpolation < Q(11, 1000)
    extension = 10 * 12 * (EDGE - Q(3, 10))
    assert Q(34, 10) - Q(11, 1000) - Q(8, 100000) - extension > Q(337, 100)
    assert 12 - 8 > Q(337, 100)  # Tail.

    # x=i/20 and y=j/1000. The two bounding rays meet column i
    # at j=11i and j=15i, respectively.
    trig = circles()
    assert all(0 <= 50 * a + u * b <= 150 for a, b, _, _ in ROWS for u in (11, 15))
    least = 1000 * UNIT
    where = None
    for i in range(241):
        for j in range(11 * i, 15 * i + 1):
            value = 5 * i * UNIT
            for a, b, c, d in ROWS:
                s, t = trig[50 * a * i + b * j]
                value += c * s + d * t
            if value < least:
                least = value
                where = i, j
    assert least == 340 * UNIT and where == (0, 0)
    print("Minimum numerator", least, "over", 100 * UNIT, "at", where)


def cases():
    goal = Q(36, 7)
    # j <= 3. One unequal adjacency, then four remaining gaps.
    assert Q(32, 3) > (goal - 2) * PI_HIGH + EXCESS
    # j = 4. Two disjoint adjacencies, or four consecutive minima.
    for i, j in combinations(range(6), 2):
        disjoint = any(
            len({a, b, i, j}) == 4 and abs(i - a) == abs(j - b) == 1
            for a, b in product(range(6), repeat=2)
        )
        assert disjoint or (i, j) in ((0, 1), (4, 5))
    assert (4 + Q(4, 3) - goal) * PI_LOW > EXCESS
    assert Q(16, 3) > (goal - 2 - Q(8, 5)) * PI_HIGH + EXCESS
    # j = 5. Confirm the six zeros for every position of the longer gap.
    for k in range(6):
        signs = [1 if j == k else -1 for j in range(6)]
        zeros = {(b - a, sum(signs[a:b])) for a, b in combinations(range(7), 2)}
        assert all((a, b) in zeros for a, b, _, _ in ROWS)
    assert (6 - 4 * Q(22, 100)) * Q(3156, 1000) > goal * PI_HIGH + EXCESS
    assert (6 - 4 * EDGE) * Q(337, 100) > goal * PI_HIGH + EXCESS
    assert ((6 - 4 * EDGE) * Q(3, 4) / (1 - EDGE) - goal) * PI_LOW > EXCESS
    # j = 6. One seven-point Fourier ladder.
    assert 6 * Q(6, 7) == goal
    assert 6 * sum(Q(2 * k, 7) for k in range(7)) / 7 == goal
    print("Seven orthogonal dates, sharp action in units of pi hbar", goal)


def two_clocks():
    # Two Fourier factors, seven and three levels. Dates in units of Delta.
    for k in (1, 2, 101, 10000):
        dates = [7 * k * (j // 7) + j % 7 for j in range(18)]
        assert dates[:7] == list(range(7)) and dates == sorted(set(dates))
        for a, b in combinations(dates, 2):
            h = b - a
            assert h % 7 or (h % (7 * k) == 0 and (h // (7 * k)) % 3)
        mean = (
            sum(Q(2 * i, 7) + Q(2 * j, 21 * k) for i, j in product(range(7), range(3)))
            / 21
        )
        assert 6 * mean == Q(36, 7) + Q(4, 7 * k)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    records()
    run_path(str(Path(__file__).with_name("quarters.py")))["check"]()
    SIX["grid"]()
    SIX["bounds"]()
    sector()
    cases()
    two_clocks()
