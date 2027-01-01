"""Recover the two full tours from local entries and check the ambiguous starts."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "reports.py"))
PERIOD = 6480
N = PERIOD * 12
SPAN = N + 11


def archive(name, digest):
    body = decompress((HERE / name).read_bytes())
    assert sha256(body).hexdigest() == digest
    return body


def local(stream):
    books, last = [], []
    for _ in range(38):
        last.append(stream[0])
        size = int.from_bytes(stream[1:5], "little")
        books.append(stream[5 : 5 + size])
        stream = stream[5 + size :]
    return books, last, stream


def match(near, books, initial, primary, swap=False):
    # Check a proposed order against the local sequences. Each directed send
    # consumes the next matching receipt. No per-purchase cuts are read.
    last = initial.copy()
    cursor = [0] * 38
    visits = []
    rows = bytearray()
    for j in range(SPAN):
        u = primary if j % (PERIOD + 1) != PERIOD else 65 - primary
        if swap and j in (6480, 6481):
            u = 65 - u
        rows.extend(last[32:34])
        counts = [0, 0]
        touched = 0
        origin = 41
        while u != 40:
            touched |= 1 << u
            k = cursor[u]
            assert books[u][k] == origin
            d = books[u][k + 1]
            assert d == (last[u] + 1) % 3
            last[u] = d
            cursor[u] += 2
            if u in (32, 33):
                counts[u - 32] += 1
            origin = 3 + u
            u = near[u][d]
        visits.append(touched)
        rows.extend(counts)
    assert cursor == list(map(len, books))
    return rows, visits


def orders(visits, primary):
    # Possible positions of the other buyer among the primary grants.
    blocks = {i * (PERIOD + 1) - 1: visits[i * (PERIOD + 1) - 1] for i in range(1, 12)}
    major = [x for j, x in enumerate(visits) if j not in blocks]
    assert len(major) == N
    intervals = []
    tests = []
    for i, (j, mask) in enumerate(blocks.items(), 1):
        t = i * PERIOD
        low = high = t
        while low and not (major[low - 1] & mask):
            low -= 1
        while high < N and not (major[high] & mask):
            high += 1
        if low < t:
            tests.append(j)
        if high > t:
            tests.append(j + 1)
        assert not intervals or low > intervals[-1][1]
        intervals.append((low, high))
    assert (
        tests
        == {
            32: [6480, 6481, 25923, 32404, 32405, 38886, 51848, 71290],
            33: [
                6481,
                12961,
                12962,
                25923,
                32404,
                45366,
                51847,
                51848,
                58328,
                58329,
                64810,
                71290,
                71291,
            ],
        }[primary]
    )
    print(
        primary,
        "compatible orders",
        prod(b - a + 1 for a, b in intervals),
        "adjacent comparisons",
        len(tests),
        "widths",
        [b - a + 1 for a, b in intervals],
    )


def table(near, cold):
    stream = memoryview(
        archive(
            "local.gz",
            "69901db2cb86e6355db49927ece172099c1499ffde7b6baa688aff414ea34e51",
        )
    )
    runs = []
    for p in (32, 33):
        books, last, stream = local(stream)
        assert last == cold
        raw, visits = match(near, books, last, p)
        orders(visits, p)
        if p == 32:
            other, _ = match(near, books, last, p, True)
            start = 6481 * 4
            assert raw[start : start + 2] == bytes([1, 1])
            assert other[start : start + 2] == bytes([0, 0])
            assert (
                raw[: start - 4] == other[: start - 4]
                and raw[start + 4 :] == other[start + 4 :]
            )
        runs.append(raw)
    assert len(stream) == 0
    # Only now unseal the direct per-purchase readings.
    assert b"".join(runs) == archive(
        "two.gz", "988d9a8d165c3bf0d63151d9071145ee15985d0f57abe6674f7f98ada682f429"
    )
    return runs


def measure(runs):
    cells = Counter()
    count = [0] * 4
    wrong = 0
    for b in range(12):
        x = y = h = p = q = 0
        for k in range(PERIOD):
            i = 4 * (b * (PERIOD + 1) + k)
            j = 4 * ((k % 12) * (PERIOD + 1) + (b + (k // 12) * 5172) % PERIOD)
            u, v, aa, ab = runs[0][i : i + 4]
            w, z, ba, bb = runs[1][j : j + 4]
            assert (u, v) == (w, z)
            cells[3 * u + v] += 1
            x += u == 1
            y += v == 1
            h += u == v == 1
            p += ab
            q += ba
            for col, value in enumerate((aa, ab, ba, bb)):
                count[col] += value
        assert (x, p) == (3572, 1596)
        wrong += 9 * (PERIOD * h - x * y) != -p * q
        if b == 0:
            assert (y, h, q) == (3587, 1936, 1568)
    assert wrong == 12
    marks = [cells[i] for i in range(9)]
    assert marks == [3825, 9892, 3734, 9940, 23104, 9820, 3803, 9868, 3774]
    a, b, c, d = [F(v, N) for v in count]
    f, g = [F(sum(marks[i] for i in ids), N) for ids in ((3, 4, 5), (1, 4, 7))]
    assert f == g == a / 3 == d / 3 == F(893, 1620)
    assert b / 3 == c / 3 == F(133, 1620)
    assert F(marks[4], N) == F(361, 1215) == f * g - b * c / 9
    print(
        N,
        "paired positions, issues",
        count,
        "doors",
        marks,
        "failed single cycles",
        wrong,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    contacts, body = R["load"]()
    initial = next(R["rows"](body))[1][0]
    measure(table(contacts, initial))
