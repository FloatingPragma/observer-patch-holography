"""Compare individual reports at 18 with a later paired report at 32."""

from bisect import bisect_right
from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parents[1]
L = run_path(str(HERE / "read.py"))


def compare(job, data, book, turn):
    a, b = map(bool, job[:2])
    _, arrivals, reports, _, _, _ = data
    r = 240 + 12 * turn
    base = 300 + 15 * turn
    indices = [i for i, (t, _) in enumerate(reports) if r < t <= r + 12]
    pairs = []
    for i in indices:
        sent = book.sent[11][18][i]
        got = book.got[18][11][i]
        t = bisect_right(book.ticks[18], got)
        z = sent - bisect_right(book.ticks[11], sent)
        assert reports[i] == [t, z]
        pairs.append((t - r, z - base))
    pulses = [
        t - r
        for (_, x), (_, y), (t, z) in zip(reports, reports[1:], reports[2:])
        if r < t <= r + 12 and (z - y == 5 or (y - x, z - y) == (4, 3))
    ]
    assert pulses == [1] * b + [7] * a
    assert pairs[0] == (1, 4 + b) and pairs[2:] == [(5, 10), (7, 12 + a), (10, 15)]
    assert pairs[1][1] == 6

    end = 261 + 12 * turn
    first, second = [
        (pos, heard, m) for pos, heard, m in arrivals if pos in (end - 2, end)
    ]
    for j, (pos, heard, m) in enumerate((first, second)):
        assert heard == [m]
        assert pos in book.got[32][(21, 25)[j]]
        assert pos - bisect_right(book.ticks[32], pos) == 129 + 6 * turn + j
    # Even the last report precedes the reference receipt by matched payments.
    assert book.front(32, end - 2, False)[18] == book.got[18][11][indices[-1]] + 1
    assert first[2] == [420 + 15 * turn, 416 + 15 * turn]
    delta = tuple(y - x for x, y in zip(first[2], second[2]))
    assert delta == (2 * a, max(2 * a, 3 * b))
    return tuple(pairs), delta


def check(name, digest):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == digest
    start = name == "start"
    dates = (0, 12, 35, 68, 85) if start else (0, 51, 52, 53, 54, 55)
    shifts, budgets = ((0,), (300, 462)) if start else ((2, 11), (246, 402))
    totals = Counter()
    for priority, (flag, cold, _, rows) in zip(
        (False, True), json.loads(raw), strict=True
    ):
        assert flag == priority
        slots, _, _ = L["X"]["initial"](1744, flag, cold)
        jobs = product(dates, dates, shifts, budgets)
        for (job, data), key in zip(rows, jobs, strict=True):
            assert job == list(key)
            a, b = map(bool, job[:2])
            book = L["Books"](slots, data[3])
            for j in range(5) if start else (-10, -9):
                reports, _ = compare(job, data, book, j + job[2])
                delay = b and (j != -10 or a)
                assert reports[1][0] == 2 + delay
                totals[j, a, b] += 1
    print(
        name, sum(totals.values()), "paired readings across", len(rows) * 2, "releases"
    )
    if not start:
        print(
            "Second report arrives early on",
            totals[-10, False, True],
            "B-only releases",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check("start", "78d9274acc607335983425715109b1c91977c77f2c5576b6d8340156d8b60156")
    check("both", "8a03bac398158f663e90f6dcfdf808706156aac140afe665e6fba9ee631bb154")
