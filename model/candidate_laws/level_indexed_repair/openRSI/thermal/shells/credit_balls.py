"""Read the signed paths, contact balls and rate bounds in CREDIT_BALLS.md."""

from collections import Counter, deque
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A, B = 381, 1360
PROBES = "2d2756458b82c92cbca7a0caaf6a4c57965df3463c1a6e91d1f44d775ea04649"
EXTENSION = "de445ec5f80ba4af3f2557158a732cda86822f5832b3f207ae54588d4a8774e0"
# Pulse, A gap, B gap, enclosing station. Never compare the cuts between probes.
PAIRS = [
    (1, (444, 692), (87, 765), B),
    (16, (318, 574), (283, 939), B),
    (16, (574, 1244), (939, 1209), A),
    (250, (860, 1646), (1055, 1481), A),
    (250, (1646, 3450), (1481, 3645), B),
]
# I, J, K, L at each pulse from TWENTY_SIGNS.
STOPS = [
    (16, A, 574, 1244),
    (16, B, 939, 1207),
    (16, A, 318, 568),
    (16, B, 283, 939),
    (23, A, 286, 288),
    (23, B, 159, 533),
    (23, A, 288, 832),
    (23, B, 653, 655),
]


def load(name, digest):
    raw = decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def paths(radial):
    links, books, _ = radial["pair_data"]()
    paid = books[1]
    sink, header, _, _ = load("two_wells.json.gz", radial["PAIR_SHA"])
    prefix = dict(load("receiver_843.json.gz", PROBES))[2124]
    assert len(prefix) == 23
    rows = prefix + load("credit_balls.json.gz", EXTENSION)
    assert len(rows) == 250 and sum(map(len, rows)) == 178520 and len(rows[-1]) == 3741
    hand = {v: (k + sum(paid[v][:3])) % 3 for v, _, _, _, k in header}
    for row in rows:
        v = 843
        for pay in row:
            assert pay == v
            v = links[pay][hand[pay]]
            hand[pay] = (hand[pay] + 1) % 3
        assert v == sink
    for j, (a, b), (c, d), outer in PAIRS:
        row = rows[j - 1]
        assert row[a] == row[b] == A and row[c] == row[d] == B
        assert (a < c < d < b) if outer == A else (c < a < b < d)
    for j, u, a, b in STOPS:
        row = rows[j - 1]
        assert row[a] == row[b] == u and a < b and u not in row[a + 1 : b]
    return links, paid, rows


def distances(u, links, paid):
    # Check that the opening purchase actually used the contacts at these radii.
    cover = {u: 0}
    todo = deque([u])
    while todo:
        m = todo.popleft()
        assert min(paid[m]) > 0
        if cover[m] == 9:
            continue
        for v in links[m]:
            assert v in links and m in links[v]
            if v not in cover:
                cover[v] = cover[m] + 1
                todo.append(v)
    assert Counter(cover.values()) == {0: 1, **{k: 3 * k for k in range(1, 10)}}
    return cover


def dates(row, u, distance, radius):
    # Index 0 is the directly funded launcher. At every later index the
    # named worker just received the previous payment and is about to issue.
    ticks = 0
    result = {}
    for i, pay in enumerate(row[1:], 1):
        ticks += int(distance.get(pay, 10) <= radius)
        if pay == u:
            result[i] = ticks
    return result


def window(a, b):
    # For A dates x and B dates y compare x against offset + r*y.
    # Every lower bound for the offset must be below every upper bound.
    low = Q()
    high = None
    for (t, x), (s, y), (i, h), (k, z) in product(
        a.items(), b.items(), a.items(), b.items()
    ):
        if t > s and i < k:
            # h-r*z < offset < x-r*y
            if y == z:
                assert x > h
            if y < z:
                low = max(low, Q(h - x, z - y))
            if y > z:
                bound = Q(x - h, y - z)
                high = bound if high is None else min(high, bound)
    return low, high


def unit_witness(a, b, scale):
    # Construct a strict merged order at rate one, independently of window().
    y = {i: scale * z for i, z in b.items()}
    below = [x - z for i, x in a.items() for k, z in y.items() if i < k]
    above = [x - z for i, x in a.items() for k, z in y.items() if i > k]
    if below and above:
        shift = (max(below) + min(above)) / 2
    elif below:
        shift = max(below) + 1
    elif above:
        shift = min(above) - 1
    else:
        shift = Q()
    merged = sorted(list(a.items()) + [(k, z + shift) for k, z in y.items()])
    assert all(first[1] < second[1] for first, second in zip(merged, merged[1:]))


def common(windows):
    return max(x for x, _ in windows), min(y for _, y in windows if y is not None)


def uniform(rows, distances):
    columns, scans = [], []
    small_b = []
    bright = run_path(str(HERE.parents[2] / "three_phase.py"))["bright"]
    for radius in range(10):
        books = {
            (j, u): dates(row, u, distances[u], radius)
            for j, row in enumerate(rows, 1)
            for u in (A, B)
        }

        def gap(j, u, start, end):
            series = books[j, u]
            return series[end] - series[start]

        columns.append(
            [gap(j, u, *ends) for j, x, y, _ in PAIRS for u, ends in ((A, x), (B, y))]
        )
        readings = [gap(*stops) for stops in STOPS]
        scans.append(readings)
        print("Uniform radius", radius, "five pairs", *columns[-1])
        for step in readings:
            assert [x for x in range(3) if bright(0, step, 1, x)] == [step % 3]
        if radius < 6:
            continue
        windows = [window(books[j, A], books[j, B]) for j in range(1, 251)]
        bad = [j for j, (x, y) in enumerate(windows, 1) if y is not None and x >= y]
        assert bad == ([250] if radius == 6 else [])
        low, high = common(windows)
        print("Failed pulses", bad, "common lower and upper limits", low, high)
        print("I J K L twice", readings, "dial indices", [c % 3 for c in readings])
        if radius == 6:
            assert windows[15] == (Q(40, 43), Q(99, 97))
            assert windows[22] == (Q(1, 28), Q(27, 10))
            assert windows[249] == (Q(59, 56), Q(69, 80))
        if radius == 7:
            small_b = [books[j, B] for j in range(1, 251)]
            assert windows[0][0] == low == Q(108, 97)
            assert windows[249][1] == high == Q(98, 101)
        if radius == 8:
            assert common(windows[:-1]) == (Q(128, 123), Q(79, 75))
            assert (
                windows[0][0]
                == low
                == Q(128, 123)
                > Q(26, 25)
                == high
                == windows[249][1]
            )
        if radius == 9:
            # A uses nine contacts, B uses seven. For B credits weighted by
            # 38/25 the unscaled limit interval contains the new unit rate.
            mixed = [window(books[j, A], b) for j, b in enumerate(small_b, 1)]
            left, right = common(mixed)
            assert left == Q(146, 97) < Q(38, 25) < Q(190, 123) == right
            for j, b in enumerate(small_b, 1):
                unit_witness(books[j, A], b, Q(38, 25))
                unit_witness(books[j, A], books[j, B], Q(1))
            print("A nine B seven", left, right)
            assert low == Q(73, 74) < 1 < Q(164, 155) == high
    assert scans[0] == [1] * 8
    assert scans[6] == [99, 95, 74, 86, 2, 112, 162, 2]
    assert scans[7] == [129, 121, 88, 115, 2, 145, 210, 2]
    assert scans[8] == [158, 148, 104, 147, 2, 180, 255, 2]
    assert scans[9] == [190, 174, 126, 182, 2, 216, 296, 2]
    return columns, scans


def weighted(columns, scans):
    # A and B may mix balls with completely different nonnegative coefficients.
    def ratio(radius, n, d):
        return max(Q(row[n], row[d]) for row in columns[: radius + 1])

    assert ratio(5, 4, 2) == Q(68, 64) < Q(74, 61) == 1 / ratio(5, 3, 5)
    assert ratio(6, 6, 8) == Q(69, 118) < Q(80, 112) == 1 / ratio(6, 9, 7)
    assert ratio(8, 6, 0) == Q(130, 128)
    assert ratio(8, 1, 7) == ratio(9, 1, 7) == Q(123, 125)
    assert ratio(9, 4, 0) == Q(190, 146)
    assert ratio(6, 1, 5) == Q(73, 97)
    assert ratio(9, 4, 0) * ratio(6, 1, 5) == Q(95, 97)
    assert ratio(8, 6, 0) * ratio(8, 1, 7) == Q(1599, 1600)
    assert ratio(8, 4, 2) == Q(79, 55)
    for r in range(9):
        j_gap, l_gap = scans[r][1], scans[r][3]
        tail = columns[r][5]
        assert 7920 * (j_gap - l_gap) >= 31 * l_gap + (79 * l_gap - 55 * tail)
    assert Q(scans[9][1], scans[9][3]) == Q(87, 91)
    print(
        "J/L at 1360 through eight contacts exceeds",
        Q(7951, 7920),
        "uniform nine",
        Q(87, 91),
    )


def response(harmonic, links, rows):
    graph = harmonic["graph"](links)
    coeff = harmonic["coeff"]()
    for offset, low, high in ((0, 3.13841, 3.13843), (1, 4.19388, 4.19390)):
        # The change from pulse 1 to 250 uses either pulses 1..249 or 2..250.
        counts = Counter(v for row in rows[offset : 249 + offset] for v in row)
        potential = harmonic["lift"](
            links, graph, coeff, {u: [counts[u]] for u in links}
        )
        diff = potential[B] - potential[A]
        assert low + 0.000003 < diff < high - 0.000003
        print("Harmonic change at offset", offset, diff)


def check():
    harmonic = run_path(str(HERE / "harmonic.py"))
    links, paid, rows = paths(harmonic["R"])
    reach = {u: distances(u, links, paid) for u in (A, B)}
    columns, scans = uniform(rows, reach)
    weighted(columns, scans)
    response(harmonic, links, rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
