"""Predict observer 33's next contact from a paid panel and one current report."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
from math import floor, isqrt
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "calls.py"))
H = run_path(str(HERE / "hull.py"))


def forecast(G):
    # Read the three response fractions from the independent work contrasts.
    (a, x, y), (_, b, z), (_, _, c) = G
    r = a - x * y / z, b - x * z / y, c - y * z / x
    left, _, right = (t / (1 - t) for t in r)
    return r, left / (left + right)


def prefix(peers, row):
    book = bytes.fromhex(row[1][C["SITES"].index(33)])
    at = inward = issue = 0
    while at < len(book):
        i = book[at]
        assert i == issue % 3
        at += 1
        issue += 1
        door = 1 << i
        inward &= ~door
        if at < len(book) and book[at] >= 3:
            assert peers[33][book[at] - 3] == C["ARMS"][i]
            at += 1
            inward |= door
        else:
            yield issue, door, inward | door


def observed(peers, row):
    count = Counter()
    example = {}
    cases = Counter()
    # Omit the final record as a predictor since its successor is unavailable.
    for (issue, door, mask), (later, _, successor) in pairwise(prefix(peers, row)):
        # In cyclic order after the failed call, only successive prefixes occur.
        first = {1: 2, 2: 4, 4: 1}[door]
        assert door & mask and successor in (first, 7 ^ door, 7)
        if mask == 7:
            assert successor == 7 ^ door
        if mask == 4:
            cases[successor] += 1
        if mask == 5:
            assert door in (1, 4)
            assert successor == (1 if door == 4 else 6)
            count[successor] += 1
            example.setdefault(successor, (issue, later))
    assert set(count) == {1, 6}
    assert set(cases) == {1, 3, 7}
    return (
        count[1],
        count[6],
        example[1],
        example[6],
        tuple(cases[k] for k in (1, 3, 7)),
    )


def margin(p):
    m, scale = max(p, 1 - p), 10**10
    assert F(1, 2) <= m < 1
    # Round 2(sqrt(m)-m) down, checking the last digit by squaring.
    k = floor(isqrt(int(4 * scale**2 * m)) - 2 * scale * m)
    if (F(k + 1, scale) + 2 * m) ** 2 <= 4 * m:
        k += 1
    assert (F(k, scale) + 2 * m) ** 2 <= 4 * m < (F(k + 1, scale) + 2 * m) ** 2
    return f"0.{k:010d}"


def check():
    panels = list(map(forecast, H["read"]()))
    assert C["ARMS"] == (96, 38, 0)
    for u in (96, 0):
        assert u not in C["LEAVES"] and 136 in C["D"][u]
    data = decompress((C["HERE"] / "calls.gz").read_bytes())
    assert sha256(data).hexdigest() == C["DIGEST"]
    records = []
    for (books, peers, first, _), rows in zip(
        C["SRC"]["captures"](), json.loads(data), strict=True
    ):
        start = {
            u: (first[u] + sum(w.count(i) for i in range(3))) % 3
            for u, w in books.items()
        }
        reports = []
        for name, periods, row in zip(C["NAMES"], C["PERIODS"], rows, strict=True):
            words = C["read"](name, periods, start, peers, row)
            for w in words[::2]:
                assert all(a + b <= 1 for a, b in zip(w, w[1:] + w[:1], strict=True))
            cnt = C["totals"](words)
            a, b = cnt[4, 1], cnt[1, 4]
            p = F(a, a + b)
            r, predicted = panels["ABCD".index(name[0])]
            assert r == tuple(F(sum(w), len(w)) for w in words)
            match = name in ("A2", "B", "C", "D2")
            assert (p == predicted) == match
            if match:
                law = {pair: F(v, sum(cnt.values())) for pair, v in cnt.items()}
                assert C["contacts"](law) == C["SRC"]["volumes"](r)
            actual = observed(peers, row)
            if name == "C":
                assert actual[-1] == (36, 8, 55)
            if name == "D2":
                assert actual[:4] == (77, 108, (12, 13), (22, 24))
            reports.append((name, actual, a, b, p, predicted, margin(p)))
        records.append(reports)
    assert len(records) == 2 and records[0] == records[1]
    print(
        "schedule prefix counts, issue examples & singleton successors | cycle counts p work-p TV"
    )
    for line in records[0]:
        print(*line)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
