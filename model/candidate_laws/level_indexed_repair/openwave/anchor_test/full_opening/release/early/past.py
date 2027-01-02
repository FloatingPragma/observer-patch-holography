"""What can W and the other workers predict from a signed causal past?"""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE.parents[4] / "openRSI/phase_marks/seven.py"))
BASE = S["SIX"]
W = 35
DATES = range(25, 43)


def books():
    data = {}
    setup = {}
    for folder, digest in BASE["ARCHIVES"].items():
        raw = decompress((HERE.parent / folder / "books.json.gz").read_bytes())
        assert sha256(raw).hexdigest() == digest
        strings, rows = json.loads(raw)
        table = list(map(bytes.fromhex, strings))
        for flip, n, bid, t, amount, mark, prep, pages in rows:
            if bid not in BASE["BIDS"] or amount not in (0, 3):
                continue
            before = tuple(table[k] for k in prep)
            assert setup.setdefault((flip, bid), before) == before
            trial = flip, bid, t, n
            assert trial not in data and len(pages) == 38
            if amount:
                assert mark == 2 * t - 1
            else:
                assert t == 0
            data[trial] = [table[k] for k in pages]
    assert set(data) == set(
        product((False, True), BASE["BIDS"], (0, *DATES), (96, 102))
    )
    return data


def common(a, b):
    """Length of the longest identical local prefix, even if one book ends."""
    low, high = 0, min(len(a), len(b)) + 1
    while low + 1 < high:
        mid = (low + high) // 2
        if a[:mid] == b[:mid]:
            low = mid
        else:
            high = mid
    return low


def trim(words, lengths, edges):
    """Greatest predecessor-closed subprefix of the proposed lengths."""
    end = lengths.copy()
    changed = True
    while changed:
        changed = False
        for u, v, sent, received in edges:
            count = words[u].count(sent, 0, end[u])
            if words[v].count(received, 0, end[v]) <= count:
                continue
            # Remove the first unmatched receipt and everything after it.
            low, high = 0, end[v]
            while low + 1 < high:
                mid = (low + high) // 2
                if words[v].count(received, 0, mid) <= count:
                    low = mid
                else:
                    high = mid
            end[v] = low
            changed = True
    return end


def earlier_bit(pages, doors, slots, n):
    """13's last intake before a particular issue, read through W receipt 88."""
    w, a, b = pages[W], pages[22], pages[13]
    assert w[:178].count(251 + slots[W].index(22)) == 44
    assert sum(x >= 251 for x in w[:178]) == 88
    assert w[177] == 251 + slots[W].index(22)
    assert a[263] == 248 + doors[22].index(W)
    assert a[:264].count(a[263]) == 44
    assert a[262] == 251 + slots[22].index(13)
    assert a[:263].count(a[262]) == 59
    code = 248 + doors[13].index(22)
    paid = 0
    for _ in range(59):
        paid = b.index(code, paid) + 1
    assert paid == (350 if n == 96 else 351)
    assert b[347] < 251 and all(x >= 251 for x in b[348 : paid - 1])
    return int(b[paid - 3] >= 251)


def compare():
    data = books()
    doors, order, _, _ = run_path(str(HERE.parent / "read.py"))["BASE"]["opening"]()
    counts = Counter()
    for flip in (False, True):
        slots = [row[::-1] for row in order] if flip else order
        edges = [
            (u, v, 248 + k, 251 + slots[v].index(u))
            for u, row in enumerate(doors)
            for k, v in enumerate(row)
            if v != 38
        ]
        for bid in BASE["BIDS"]:
            free = [data[flip, bid, 0, n] for n in (96, 102)]
            for page in free:
                assert len(page[W]) >= 84
                assert all(
                    (x >= 251) == (i % 2 == 0) for i, x in enumerate(page[W][:84])
                )
            free_end = list(map(common, *free))
            for t in DATES:
                pulses = [data[flip, bid, t, n] for n in (96, 102)]
                end = list(map(common, *pulses))
                shared = list(map(min, end, free_end, map(common, free[0], pulses[0])))
                assert trim(free[0], shared, edges)[W] >= 2 * t - 1
                past = trim(pulses[0], end, edges)
                last = 87 if bid in (3, 10, 23) else 86
                assert past[W] == 2 * last + 3
                assert sum(x >= 251 for x in pulses[0][W][: past[W]]) == last
                first = 93 if bid in (7, 20) else 89 if bid in (3, 6, 10, 23) else 87
                assert end[W] == 2 * first + 1 + flip
                for n, pages in zip((96, 102), pulses, strict=True):
                    suffix = pages[W][2 * t - 1 :]
                    assert suffix[0] < 251
                    bits = S["company"](suffix, first - t)
                    if n == 96:
                        short = bits
                    else:
                        assert short[:-1] == bits[:-1] and short[-1] != bits[-1]
                        assert short[-1] == int(first == 89)
                    if bid == 3:
                        assert bits[-1] == 1 - earlier_bit(pages, doors, slots, n)
                counts[last, first] += 1
    assert counts == {(87, 89): 108, (86, 89): 36, (86, 93): 72, (86, 87): 216}
    print(
        "Last receipt with identical signed past and first changed company bit",
        dict(counts),
    )
    print("13 predicts W receipt 89 on bid 3 in 72 interventions")


if __name__ == "__main__":
    compare()
