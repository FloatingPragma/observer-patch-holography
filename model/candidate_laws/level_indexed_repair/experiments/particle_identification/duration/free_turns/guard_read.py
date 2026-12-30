"""Bounds on the remote report for independent orders at every intake."""

from collections import Counter, defaultdict
from functools import reduce
from itertools import groupby, permutations, product
from operator import or_
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "seal_read.py"))
RADAR = LAB["RADAR"]


def writes(mask, reports):
    """Does the reader reach exactly the first pair for the first time?"""
    if mask == 3:
        return False
    for report in reports:
        mask |= report
        if mask == 3:
            return True
    return False


def past_books(level, chart, past):
    """Follow each receipt to its numbered issue, backwards from W."""
    t = 2*4**level
    w = 2*t+3
    contacts = RADAR["EXTENT"]["contacts"]
    books = {int(k): bytes.fromhex(word) for k, word in past.items()}
    assert len(books[w]) == 33 and sum(x % 8 >= 3 for x in books[w]) == 18
    orders = {}
    sent = defaultdict(list)
    for u, book in books.items():
        doors = contacts(level, u)
        # Standard collectors, none of the chosen labels is a protected drain.
        order = sorted(v for v in doors if v//2 % 257 != 139)
        orders[u] = chart[u][1] if u in chart else order
        for i, op in enumerate(book, 1):
            if op % 8 < 3:
                sent[u, doors[op % 8]].append((i, op >> 3))

    # No order inside a group affects its union or the list of later payments.
    used = {}
    todo = [(w, len(books[w]))]
    while todo:
        u, end = todo.pop()
        if used.get(u, 0) >= end:
            continue
        used[u] = end
        ordinal = Counter()
        for op in books[u][:end]:
            if op % 8 >= 3:
                v = orders[u][op % 8 - 3]
                i, mask = sent[v, u][ordinal[v]]
                assert mask == op >> 3
                ordinal[v] += 1
                todo.append((v, i))

    return {u: books[u][:end] for u, end in used.items()}, orders, sent


def bounds(level, chart, sources, past):
    books, _, _ = past_books(level, chart, past)
    tags = {v: 1 << i for i, v in enumerate(sources)}
    forced, possible, actual = set(), set(), set()
    for u in books:
        mask = tags.get(u, 0)
        for incoming, rows in groupby(books[u], lambda op: op % 8 >= 3):
            bits = [x >> 3 for x in rows]
            if not incoming:
                assert all(x == mask for x in bits)
                continue
            assert len(bits) <= 3
            if writes(mask, bits):
                actual.add(u)
            outcomes = {writes(mask, order) for order in permutations(bits)}
            if True in outcomes:
                possible.add(u)
            if False not in outcomes:
                forced.add(u)
            mask = reduce(or_, bits, mask)
    assert forced <= actual <= possible
    return forced, actual, possible


def compare(data, earlier):
    totals = Counter()
    assert set(data) == {"2", "3", "4"}
    for level in (2, 3, 4):
        t = 2*4**level
        original = earlier[f"1477/{level}/0"]
        rows = data[str(level)]
        assert len(rows) == 16
        for left, right, altered, extra in product((0, 1), repeat=4):
            stem = f"{left}/{right}/"
            row = rows[stem + f"{altered}/{extra}"]
            predicted = LAB["price"](row["page"], True)
            chart = {int(k): list(v) for k, v in original["chart"].items()}
            if altered:
                chart[2*t+1][1] = [0, 4*t, 2*t+6]
            cost, books = LAB["measured"](t, chart, row, left, right)
            if not (altered or extra):
                baseline = original["rows"][stem + "1"]
                for key in ("events", "sha256", "words", "marks"):
                    assert baseline[key] == row[key]
                assert baseline["pages"][5][1][0] == row["page"]
            assert row["traffic"] == rows[stem + "0/0"]["traffic"]
            near, far = (([274, 104, 258], [360, 362]) if level == 2 else
                         ([2*t+114, 3*t+8, 2*t+98], [46, 56]))
            sources = near + ([14, far[1]] if extra else far)
            forced, actual, possible = bounds(level, chart, sources, row["past"])
            assert bool(row["page"]) == bool(actual)
            if row["page"]:
                assert (row["page"] & 0xFFFFFFFF)-1 in actual
            if cost == 3:
                assert forced == {0}
            else:
                assert not forced and possible == (set() if extra else {2*t+1})
            false_prompt = altered and not extra and cost == 4
            assert (predicted != cost) == bool(false_prompt)
            totals[extra, altered, predicted == cost] += 1
    assert totals == {(0, 0, True): 12, (0, 1, True): 9, (0, 1, False): 3,
                      (1, 0, True): 12, (1, 1, True): 12}
    print("Fourth label nearby, altered priority, correct", dict(totals))


def main():
    data = RADAR["load"]("guard_order.json.gz",
                         "13d0fb437715903b600f324dbde01fc7917613895a948ec915982b09eb707ad5")
    earlier = RADAR["load"]("shift_seal.json.gz",
                            "a4c855a784638c7f5dc837d88cced2dbdc6a69c8f2a95d4b96ebc0b47dcdc826")
    compare(data, earlier)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
