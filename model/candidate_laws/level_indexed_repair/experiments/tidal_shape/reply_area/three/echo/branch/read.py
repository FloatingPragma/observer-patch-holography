"""Replay the payment words, compare the four local histories and bound both ratios."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE.parent / "read.py"))
R = E["R"]
ROUTE = E["ROUTE"]
DIGEST = "1ea385642e3c40d4921d90ceffb9807f46bf7ebe070d31e8c7c54adeda6cae27"
BRANCH = (
    (13113, 5190, 2457, 1128),
    (5190, 13840, 6552, 3008),
    (2457, 6552, 17199, 7896),
    (1128, 3008, 7896, 17296),
)


def chart(row, added):
    ids = row["sites"]
    basic = dict(row, depth=2, kind="long")
    if added:
        assert ids[14] == 35 and row["doors"][14] == [row["sink"], row["sink"], 18]
        assert row["incoming"][14] == [18, -1, -1]
        for name in ("sites", "addresses", "doors", "incoming"):
            basic[name] = row[name][:14]
        basic["doors"][8] = [7, row["sink"], 9]
        peers = sorted((7, 9), reverse=row["priority"])
        basic["incoming"][8] = peers + [-1]
    doors, slots = R["contacts"](basic, 1)
    if added:
        assert row["doors"][8] == [7, 35, 9]
        assert row["incoming"][8] == sorted((7, 35, 9), reverse=row["priority"])
        doors = [[15 if v == 14 else v for v in d] for d in doors]
        doors[8][1] = 14
        doors.append([15, 15, 8])
        slots[8] = {ids.index(u): 3 + i for i, u in enumerate(row["incoming"][8])}
        slots.append({8: 3})
    return doors, slots


def survey(row, graph, hands, lane, added):
    sites = row["sites"]
    dose = 29778 if added else 5894
    counts = []
    assert len(row["purchases"]) == 8
    for i in ROUTE:
        for m in (dose, dose - 1):
            tail = [bytes.fromhex(w) for w in row["purchases"][f"{sites[i]}-{m}"]]
            grant = [m * int(k == i) for k in range(len(sites))]
            end, *_ = R["settle"](row, graph, grant, hands, lane, tail, 1)
            assert (end == hands) == (m == dose)
            if m == dose:
                assert all(w.count(0) == w.count(1) == w.count(2) for w in tail)
                counts.append(tuple(tail[j].count(0) for j in ROUTE))
    assert tuple(counts) == (BRANCH if added else E["PRICES"])
    assert counts == list(zip(*counts, strict=True))
    widths = [
        counts[i][i] + counts[i + 1][i + 1] - 2 * counts[i][i + 1] for i in range(3)
    ]
    assert widths == ([16573, 17935, 18703] if added else [3279, 3541, 3669])
    # The common denominator cancels. Bound each root by adjacent integers
    # in units of 10^-10 before subtracting and taking the ratio.
    a, b, c = [isqrt(w * 10**20) for w in widths]
    low = 182760 if added else 210489
    assert a + 1 < b and b + 1 < c
    assert (b - a - 1) * 100000 > low * (c - b + 1)
    assert (b - a + 1) * 100000 < (low + 1) * (c - b - 1)


def examples(row, words, graph):
    """Versions in P's expanded book. Follow the matched original payments."""
    p = 12
    match = E["match"](words, *graph)
    pilot = graph[1][p][13]
    _, dates, ends = E["clock"](words[p], pilot)
    for route, start, close, before, after in (
        ((1,), 30, 32, 14, 15),
        ((1, 0, 1), 90, 94, 40, 42),
        ((1, 0, 3, 0, 1), 210, 216, 92, 95),
    ):
        pay = (p, start - 1)
        for expected in route:
            i, k = match[pay]
            assert i == expected
            w = words[i]
            assert (k == 0 or w[k - 1] < 3) and w[k + 1] < 3
            assert k + 2 == len(w) or w[k + 2] >= 3
            pay = (i, k + 1)
        i, k = match[pay]
        assert i == p and k + 1 == close - int(not row["priority"])
        assert ends[dates[k]] + 1 == close
        assert (
            words[p][:start].count(pilot) == before
            and words[p][:close].count(pilot) == after
        )


def trial(row, extra, payer, priority, added):
    sites = [0, 3, 5, 7, 12, 14, 16, 33, 18, 9, 20, 2, 8, payer] + (
        [35] if added else []
    )
    assert sites == row["sites"] and priority == row["priority"]
    amounts = [extra * int(v == payer) for v in sites]
    assert row["stock"] == [x + 1 for x in amounts]
    graph = chart(row, added)
    words = [bytes.fromhex(v) for v in row["words"]]
    hands, lane, *_ = R["settle"](row, graph, amounts, row["first"], 0, words, 1)
    status, shapes, obs = E["read"](words, *graph)
    if extra == 300:
        examples(row, words, graph)
        one, two, three, mixed, exits, missing = 11, 4, 1, 4, 24, 0
        if added:
            assert words[14] == bytes((3, 1))
        for i, book in zip(ROUTE, row["journals"], strict=True):
            assert len(book) == len(words[i]) + 1
            assert all(
                entry["owner"] == row["addresses"][i] and entry["version"] == j
                for j, entry in enumerate(book)
            )
            credits = 0
            for v, entry in zip(words[i], book[1:], strict=True):
                credits += int(v >= 3)
                assert entry["clock"]["credit"] == credits
                assert entry["kind"] == ("credit" if v >= 3 else "debit")
    elif added:
        missing = int(payer == 21)
        one, two, three, mixed, exits = 857, 357 - missing, 89, 280, 1940
    else:
        one, two, three, mixed, exits, missing = 847, 362, 105, 248, 1960, 0
    assert shapes == {(1,): one, (1, 0, 1): two, (1, 0, 3, 0, 1): three}
    assert status == Counter(
        timed=one + two + three, mixed=mixed, exit=exits, missing=missing
    )
    for shape, lag, early, credits, at_a in obs:
        assert 2 * lag == len(shape) + 1 and at_a == int(lag > 1)
        assert early == lag - int(not priority) and credits == lag + 1
    survey(row, graph, hands, lane, added)
    return status["timed"]


def check():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    rows = json.loads(raw)
    assert len(rows) == 16
    original = E["load"](HERE.parent / "returns.json.gz")
    total = 0
    for j, (extra, payer, priority) in enumerate(
        product((300, 24000), (19, 21), (False, True))
    ):
        plain, added = rows[2 * j : 2 * j + 2]
        for flag, row in enumerate((plain, added)):
            total += trial(row, extra, payer, priority, flag)
        assert plain["addresses"] == added["addresses"][:14]
        assert plain["first"] == added["first"][:14]
        if extra == 300:
            assert plain["journals"] == added["journals"]
            assert all(plain["words"][i] == added["words"][i] for i in ROUTE)
        else:
            (old,) = [
                case
                for case in original
                if case["sites"] == plain["sites"] and case["priority"] == priority
            ]
            assert old["words"] == plain["words"]
            assert plain["words"][12] != added["words"][12]
    assert 3541 * 16573 < 17935 * 3279
    print(
        "Four matched short pairs, 16 identical local journals. Timed paths across all releases:",
        total,
    )
    print("Required ratios in (2.10489, 2.10490) and (1.82760, 1.82761).")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
