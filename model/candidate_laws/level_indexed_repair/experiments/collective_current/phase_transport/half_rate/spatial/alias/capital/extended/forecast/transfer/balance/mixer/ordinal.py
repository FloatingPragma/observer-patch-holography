"""Count incoming groups, all entries and receipts on the same record."""

from collections import defaultdict, Counter
from itertools import groupby
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "read.py"))
A = M["A"]


def samples():
    for f, d in (("FILE", "FIRST"), ("LATER", "NEXT")):
        for row in M["load"](f, M[d]):
            n, s, t, k = row[:4]
            if f == "FILE":
                delay = 0
                history = row[4][-1]
            else:
                delay, _, history = row[4:]
            yield n, s, t, k, delay, history


def inspect(page, slots, w):
    received = 0
    intake = 0
    result = []
    for incoming, block in groupby(enumerate(page, 1), lambda row: row[1] % 8 >= 3):
        if incoming:
            intake += 1
            for i, v in block:
                received += 1
                if slots[v % 8 - 3] == w:
                    result.append((i, received, intake))
    return result


def check():
    layouts = {n: A["Q"]["LAB"]["layout"](n) for n in (5, 202)}
    paired = defaultdict(dict)
    for n, s, t, k, delay, hist in samples():
        _, _, rings, chart, _ = layouts[n]
        d, w, _, _ = A["roles"](rings)
        page = M["word"](hist, d)
        times = inspect(page, chart[d][1], w)
        paired[n, s, t[:2], k, delay][t[2]] = times, page
    counts = Counter()
    for (n, s, t, k, delay), p in paired.items():
        (a, p1), (b, p2) = p["f"], p["o"]
        h = 5 - {"-": 0, "f": 1, "o": 1, "b": 2}[t[1]] + delay
        sign = 1 if (k + delay) % 2 == 0 else -1
        assert min(len(a), len(b)) >= 9
        for i, (x, y) in enumerate(zip(a[:9], b[:9], strict=True), 1):
            change = sign * int(i == h)
            assert x[0] - y[0] == (2 if n == 202 else 1) * change
            assert x[1] - y[1] == (1 if n == 202 else 0) * change
            assert x[2] - y[2] == sign * int(i >= h)
        counts[
            n,
            len(
                [
                    1
                    for x, y in zip(p1[: a[8][0]], p2[: b[8][0]], strict=True)
                    if x % 8 != y % 8
                ]
            ),
        ] += 1
    assert counts == {(202, 4): 240, (5, 3): 144}
    print(
        "Right sign pairs by mounting and number of differing slots through W9", counts
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
