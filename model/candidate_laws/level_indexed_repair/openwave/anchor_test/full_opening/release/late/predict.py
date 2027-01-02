"""A prediction for W's next intake from an earlier payment at 11."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EARLY = run_path(str(HERE.parent / "early/past.py"))
DOORS, ORDER, _, _ = run_path(str(HERE.parent / "read.py"))["BASE"]["opening"]()
W = 35


def nth(word, code, ordinal):
    """One-based position of an event of the requested kind."""
    end = 0
    for _ in range(ordinal):
        end = word.index(code, end) + 1
    return end


def sent(u, v):
    return 248 + DOORS[u].index(v)


def received(flip, u, v):
    row = ORDER[v][::-1] if flip else ORDER[v]
    return 251 + row.index(u)


def single(words, u, v, ordinal):
    """There is a receipt just before this issue. Is it alone there?"""
    word = words[u]
    end = nth(word, sent(u, v), ordinal)
    assert end >= 3 and word[end - 2] >= 251
    return int(word[end - 3] < 251)


def forecast(flip, words):
    """Only 11's own book. The outgoing door does not depend on priority."""
    return single(words, 11, 14, 73)


def path(flip, words, mark, report):
    # Carry the order of W's trigger to donor 0 via matched transfers.
    stop = mark
    for u, v in ((W, 22), (22, 13), (13, 14), (14, 11), (11, 0)):
        code = sent(u, v)
        paid = words[u].index(code, stop) + 1
        ordinal = words[u].count(code, 0, paid)
        stop = nth(words[v], received(flip, u, v), ordinal)
    before = sum(x < 251 for x in words[0][:stop])
    assert before < 300
    # From 0's later decision to 11. Match the last direct receipt before
    # the report, then follow the four links ending at W's receipt 88.
    stop = nth(words[11], sent(11, 14), 73)
    assert stop == 439 - report
    ordinal = words[11].count(received(flip, 0, 11), 0, stop)
    assert ordinal == 105 - report
    paid = nth(words[0], sent(0, 11), ordinal)
    assert sum(x < 251 for x in words[0][:paid]) == 314 - 3 * report
    stop = nth(words[11], received(flip, 0, 11), ordinal)
    for u, v, k in ((11, 14, 73), (14, 13, 58), (13, 22, 59), (22, W, 44)):
        assert stop < nth(words[u], sent(u, v), k)
        stop = nth(words[v], received(flip, u, v), k)
    assert stop == 178 and sum(x >= 251 for x in words[W][:stop]) == 88
    return before


def witness():
    data = run_path(str(HERE / "read.py"))["archive"]()
    counts, amounts, arrivals = Counter(), Counter(), []
    for (flip, j, a, b), (_, words, cuts, _) in data.items():
        assert sum(x < 251 for x in words[0][: cuts[1][0]]) == 300
        report = forecast(flip, words)
        arrivals.append(path(flip, words, cuts[0][W], report))
        actual = EARLY["S"]["company"](words[W], 89)[-1]
        assert actual == report == int(a == 0)
        previous = single(words, 13, 22, 59)
        assert previous == int(a < 6)
        counts[a, b, previous, report] += 1
        amounts[a, b] += 1
    assert (min(arrivals), max(arrivals)) == (117, 174)
    assert amounts == {
        (0, 0): 64,
        (0, 1): 50,
        (1, 0): 50,
        (1, 1): 50,
        (6, 6): 64,
        (12, 12): 16,
    }
    print("Donor additions, 13's report and 11's report", dict(counts))
    # On the common 25 starts compare the greatest joint signed past.
    for flip in (False, True):
        edges = [
            (u, v, sent(u, v), received(flip, u, v))
            for u, row in enumerate(DOORS)
            for v in row
            if v != 38
        ]
        for j in range(25):
            x = data[flip, j, 0, 0][1]
            for a, b in ((1, 0), (1, 1), (6, 6), (0, 1)):
                y = data[flip, j, a, b][1]
                end = list(map(EARLY["common"], x, y))
                past = EARLY["trim"](x, end, edges)
                assert past[W] == (177 if a else 179)
                assert end[W] == (179 + flip if a else 199)


def probe_control():
    """Earlier trials at known starting amounts with no later donor grants."""
    result = Counter()
    for folder, digest in EARLY["BASE"]["ARCHIVES"].items():
        raw = decompress((HERE.parent / folder / "books.json.gz").read_bytes())
        assert sha256(raw).hexdigest() == digest
        table, rows = json.loads(raw)
        for flip, n, bid, t, dose, _, _, pages in rows:
            if bid != 3:
                continue
            words = [bytes.fromhex(table[k]) for k in pages]
            report = forecast(flip, words)
            assert report == int(n == 96)
            actual = EARLY["S"]["company"](words[W], 89)[-1]
            assert actual == report * (dose == 3)
            result[dose] += 1
    assert result == {0: 4, 1: 8, 2: 8, 3: 72}
    print("Starting amount controls by W grant", dict(result))


if __name__ == "__main__":
    witness()
    probe_control()
