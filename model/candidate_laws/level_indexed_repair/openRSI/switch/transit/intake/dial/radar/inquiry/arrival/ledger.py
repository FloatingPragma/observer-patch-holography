"""Forecast a sponsor's receipt from the other observers before consulting its reports."""

from bisect import bisect_left
from collections import Counter, defaultdict
from itertools import groupby
from hashlib import sha256
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

B = run_path(str(Path(__file__).resolve().with_name("read.py")))
P = run_path(str(Path(B["R"]["E"]["__file__"]).parent / "twins/exchange/panel.py"))
IDS = P["IDS"]


def worker_marks(paid):
    # A sponsor has only one payer. It cannot inform that payer of a
    # newer foreign mark. Set those returning components to zero, so
    # neither prediction ever needs the recipient sponsor's reports.
    known = [[(0, 0)] for _ in paid]
    known[0].extend((k, 0) for k in range(1, len(paid[0]) + 1))
    known[7].extend((0, k) for k in range(1, len(paid[7]) + 1))
    followers = defaultdict(list)
    pending = list(range(1, 7))
    while pending:
        v = pending.pop()
        while len(known[v]) <= len(paid[v]):
            j = len(known[v])
            _, w, i = paid[v][j - 1]
            k = bisect_left(paid[w], (i,))
            if len(known[w]) <= k:
                followers[w, k].append(v)
                break
            a, b = known[v][-1]
            c, d = known[w][k]
            known[v].append((max(a, c), max(b, d)))
            pending.extend(followers.pop((v, j), ()))
    assert not followers
    return known


def predict(book, h, marks, component):
    r = 0
    for is_receipt, seq in groupby(book, key=lambda x: x >= 3):
        if not is_receipt:
            continue
        for b, _ in enumerate(seq, 1):
            n = r + b
            j = marks[n][component]
            if j > marks[n - 1][component]:
                m = (-h - r) % 3
                at = 1 + (r + (h - 1) % 3) // 3
                yield j, at, r + m + 1, n, m + 3 - b
        r = n
    assert r + 1 == len(marks)


def score(book, h, marks, component, paid, y, v, report, totals, *, cap=3):
    forecasts = list(predict(book, h, marks, component))
    issues = [i for i, x in enumerate(book) if x < 3]
    assert all(book[i] == (h + k) % 3 for k, i in enumerate(issues))
    assert report == sorted(report)
    assert len(report) == len(paid[y]) and all(w == v for _, w, _ in paid[y])
    for j, at, which, n, limit in forecasts:
        actual = bisect_left(report, j) + 1
        if at > len(report):
            assert which > len(issues) and actual > len(report)
            totals["pending"] += 1
            continue
        assert at == actual and paid[y][at - 1][2] == issues[which - 1]
        wait = bisect_left(paid[v], (issues[which - 1],)) - n
        assert 0 <= wait <= limit <= 4 and wait <= cap
        totals[wait] += 1
        totals["exact" if report[at - 1] == j else "newer"] += 1
        totals["wrong if floor"] += int((n // 3) != at)
        totals["wrong if ceil"] += int(((n + 2) // 3) != at)


def control(reference):
    raw = decompress(Path(__file__).with_name("wait.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "ab5dcce9408e032c295cedc49370b8878a22fc246d8cff154d7f87daebf59659"
    )
    cases = json.loads(raw)
    assert cases[0] == reference and len(cases) == 2
    for extra, (words, reports) in enumerate(cases):
        books = list(map(bytes.fromhex, words))
        paid = B["D"]["routes"](False, books)
        known = worker_marks(paid)
        assert books[3][:11] == bytes.fromhex(reference[0][3])[:11]
        assert (26, 3, 10) == paid[4][13]
        assert (4, 6, 16, 14, 4) in predict(books[4], 0, known[4], 0)
        assert [IDS[w] for _, w, _ in paid[4][13 : 17 + extra]] == (
            [38, 40, 10, 38, 40] if extra else [38, 40, 10, 40]
        )
        assert reports[0][4:6] == [2, 4]
        assert paid[7][5] == (41, 4, 32 + extra)
        assert bisect_left(paid[4], (32 + extra,)) - 14 == 3 + extra
        local = Counter()
        score(
            books[4],
            0,
            known[4],
            0,
            paid,
            7,
            4,
            reports[0],
            local,
            cap=4 if extra else 3,
        )
        assert bool(local[4]) == bool(extra)


def check():
    counts = Counter()
    releases = 0
    rows = P["records"]()
    assert rows[1][:4] == [False, [21, 38], [0, 0, 0, 2, 0, 0, 0, 1], 1]
    control(rows[1][-1][0])
    for pr, _, hand, _, init, _, tests in rows:
        for words, reports in tests:
            books = [bytes.fromhex(a + b) for a, b in zip(init, words, strict=True)]
            paid = B["D"]["routes"](pr, books)
            known = worker_marks(paid)
            for component, (v, y) in enumerate(((4, 7), (1, 0))):
                assert P["P"]["NEAR"][v][0] == IDS[y] and not init[v]
                score(
                    books[v],
                    hand[v],
                    known[v],
                    component,
                    paid,
                    y,
                    v,
                    reports[component],
                    counts,
                )
            releases += 1
    assert releases == 3240
    assert counts == {
        0: 118101,
        1: 133007,
        2: 62370,
        3: 15986,
        "pending": 1396,
        "exact": 311616,
        "newer": 17848,
        "wrong if floor": 232032,
        "wrong if ceil": 78757,
    }
    print(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
