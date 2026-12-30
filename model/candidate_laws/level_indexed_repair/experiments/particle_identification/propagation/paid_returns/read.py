"""Identify individual outward offers and their immediate returns in two books."""

import gzip
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
runs = run_path(str(HERE / "acquire.py"))
ROUTES = runs["ROUTES"]


def contact(a, books, u, index, use):
    """Match one original by door and ordinal, including its carried marks."""
    word = books[u][index]
    door = word & 7
    assert door < 3
    v = int(a.near[u, door])
    slot = 3 + list(a.priority[v]).index(u)
    nth = sum((x & 7) == door for x in books[u][:index + 1])
    arrivals = [j for j, x in enumerate(books[v]) if x & 7 == slot]
    assert len(arrivals) >= nth
    j = arrivals[nth - 1]
    assert word >> 3 == books[v][j] >> 3
    use[u] = max(use[u], index + 1)
    use[v] = max(use[v], j + 1)
    return v, j


def answer(a, books, u, j, use):
    """Positive input forces a payment at the very next opportunity."""
    op = np.frombuffer(books[u], dtype=np.uint8) & 7
    assert op[j] >= 3
    start = j
    while start < len(op) and op[start] >= 3:
        start += 1
    available = int(a.stock[u]) - 1 + 2 * int((op[:start] >= 3).sum()) - start
    end = start + min(3, available)
    assert start < end <= len(op)
    doors = op[start:end]
    assert np.all(doors < 3)
    assert np.array_equal(doors, (int(doors[0]) + np.arange(len(doors))) % 3)
    use[u] = max(use[u], end)
    return start, end, [int(v) for v in a.near[u, doors]]


def volley(a, books, u, cut, use, *, minimum=2):
    """Offer to all three. Match each reply against the respondent's ledger."""
    op = np.frombuffer(books[u], dtype=np.uint8) & 7
    assert op[cut - 4] >= 3 and sorted(op[cut-3:cut]) == [0, 1, 2]
    returned, witnesses = {}, {}
    for k in range(cut - 3, cut):
        v, j = contact(a, books, u, k, use)
        begin, end, jobs = answer(a, books, v, j, use)
        witnesses[v] = begin, end
        if u in jobs:
            peer, r = contact(a, books, v, begin + jobs.index(u), use)
            assert peer == u
            returned[v] = r
    # The next issue closes the positive block. Silence cannot qualify.
    boundary = cut
    while boundary < len(op) and op[boundary] >= 3:
        boundary += 1
    assert 1 <= minimum <= boundary - cut <= 3
    assert sorted(returned.values()) == list(range(cut, boundary))
    payers = [int(x) for x in a.priority[u, op[cut:boundary] - 3]]
    assert payers == sorted(returned, key=returned.get)
    start, stop, jobs = answer(a, books, u, cut, use)
    assert start == boundary
    assert np.array_equal(op[start:stop], op[cut-3:cut-3+len(jobs)])
    return payers, jobs, witnesses


def measure(a, books, path, credits):
    """No seed, source direction, trial label or service counter enters."""
    use = dict.fromkeys(books, 0)
    reports = []
    previous = {}
    for i, (u, credit) in enumerate(zip(path, credits, strict=True)):
        # After spending down to one retained unit, issues = credit + 3.
        cut = 2 * credit + 3
        assert sum((x & 7) >= 3 for x in books[u][:cut]) == credit
        if i:
            # This offer was itself a return to the preceding observer.
            assert previous[u] == (cut - 3, cut)
        payers, jobs, previous = volley(a, books, u, cut, use)
        assert len(jobs) == len(payers)
        reports.append((payers, jobs))
    return reports, use


def check(raw):
    baselines = {}
    predicted = {}
    prefixes = {}
    totals = {}
    for design, a, books in runs["unpack"](raw):
        source, skip, reverse, mute = design
        path, credits, _ = ROUTES[source]
        gap = skip == path[0]
        reports, use = measure(a, books, path, credits)
        assert min(use.values()) > 0
        prefixes[design] = use
        # Every trial at this priority has the same pre-response detector books.
        for i, (u, (payers, jobs)) in enumerate(zip(path, reports, strict=True)):
            v = source if i == 0 else path[i-1]
            cut = 2 * credits[i] + 3
            measured = bytes(x & 7 for x in books[u][:cut])
            assert baselines.setdefault((u, reverse), measured) == measured
            expected = [int(w) for w in a.priority[u] if not gap or w != v]
            assert payers == expected
            if i + 1 < len(path):
                assert (path[i+1] not in jobs) == gap
            reply = bytes(x & 7 for x in books[u][cut:cut+2*len(jobs)])
            assert predicted.setdefault((u, reverse, gap), reply) == reply
        totals[design] = len(reports)
    return totals, prefixes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    results, _ = check(gzip.decompress(runs["ARCHIVE"].read_bytes()))
    for trial, count in results.items():
        print(trial, count)
