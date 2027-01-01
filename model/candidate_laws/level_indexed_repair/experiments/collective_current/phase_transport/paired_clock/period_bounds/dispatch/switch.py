"""Interchange two payers at either end of one registered contact."""
from collections import Counter
from dataclasses import replace
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PR = run_path(str(HERE / "priority.py"))
LAB = PR["LAB"]
A, B, C, U, V, Y, Z = (PR[k] for k in "ABCUVYZ")
W = LAB["step"](U, 1)
assert W == (-1, 2)
CASES = ((19, 3, 4), (22, 6, 7), (25, 12, 12), (28, 9, 9))


def panel(mask, reverse):
    import numpy as np

    sys.path.insert(0, str(LAB["HERE"].parents[6]))
    sys.path.insert(0, str(LAB["HERE"].parents[3]))
    from model.candidate_laws.level_indexed_repair.experiments.paired_ticks.acquire import registration
    from engine import Settlement

    mirror = run_path(str(LAB["LAB"]["LAB"]["legacy"] / "mirror_run.py"))
    _, sites, keep, dist, offsets = LAB["panel"](202, 1, reverse)
    openings = []

    def remember(base, u, b):
        trial, remap = registration(base, u, b)
        openings.append(trial)
        return trial, remap

    trial = (202, 1, True, 4, mask)
    pairs, words = LAB["capture"](mirror, remember, trial, reverse, (U,), stop=80)
    opening, = openings
    index = {name: i for i, name in enumerate(opening.names)}
    ids = {x: 2*index[sites[x]] + dist[sites[x]] % 2 for x in keep}
    assert ids[U] == 0 and ids[B] == opening.bea
    sites_by_id = {i: x for x, i in ids.items()}
    decode = PR["CIRCUIT"]["BOOK"]["READ"]["READ"]["decode"]
    answer = {}
    local = {}
    for u, b in product((0, 1), repeat=2):
        priority = opening.priority.copy()
        for change, x, y, z in ((u, U, B, W), (b, B, Z, U)):
            if change:
                row = priority[ids[x]]
                i, j = (row.tolist().index(ids[t]) for t in (y, z))
                row[i], row[j] = row[j], row[i]
        bank = Settlement(replace(opening, priority=priority)).advance(limit=80, reverse=reverse)
        books = {}
        for x, raw in zip(keep, words, strict=True):
            h = ids[x]
            tape = bank.words(h).tobytes()
            if not (u or b):
                assert tape.hex() == raw
            # Decode receipt slots in the original priority convention.
            original = opening.priority[h].tolist()
            mapping = [original.index(v) for v in priority[h]]
            ops = bytes(i if i < 3 else 3 + mapping[i-3] for i in (v & 7 for v in tape))
            name = sites[x]
            books[x] = tuple(decode(name, offsets[name], True, ops.hex()))
            if x in (B, U):
                for t, code in zip(tape, books[x], strict=True):
                    if (t & 7) >= 3:
                        assert LAB["step"](x, code-3) == sites_by_id[priority[h, (t & 7)-3]]
        marks = [bank.front[i, :bank.credit[ids[x]]].tolist() for i, x in enumerate((U, B))]
        if not (u or b):
            assert marks == pairs[0][1]
        answer[u, b] = books, marks
        bank.advance(reverse=reverse)
        assert bank.settled
        if not (u or b):
            assert bank.fingerprint() == pairs[0][0]
            baseline = bank
        assert np.array_equal(baseline.start, bank.start)
        for lo, hi in ((1, ids[B]), (ids[B]+1, opening.sink)):
            span = slice(bank.start[lo], bank.start[hi])
            assert np.array_equal(baseline.tape[span], bank.tape[span])
        for i, (x, setting) in enumerate(((U, u), (B, b))):
            result = bank.words(ids[x]).tobytes(), bank.front[i].tobytes()
            assert local.setdefault((x, setting), result) == result
    return answer


def signed_loops(books, u, b):
    """Check the two telescoping identities, including signs, on actual tickets."""
    ledger = run_path(str(HERE.parents[1] / "midpoint/check.py"))["ledger"]
    _, sent = ledger(books)
    x, p, q = (-3, 0), (-3, 1), (-2, 2)
    for receiver, flip, first, path, spans in (
        (U, u, 50, (B, x, p, q, W), ((54, 52), (50, 52), (51, 53), (54, 49), (49, 50))),
        (B, 1-b, 57, (U, V, A, Y, Z), ((56, 52), (49, 51), (52, 54), (53, 55), (55, 56))),
    ):
        for shift in (0, 24, 48):
            total = Counter()

            def add(left, right, sign=1):
                total[left] -= sign
                total[right] += sign

            start = [(h, i+shift) for h, (i, _) in zip(path, spans, strict=True)]
            end = [(h, j+shift) for h, (_, j) in zip(path, spans, strict=True)]
            for left, right in zip(start, end, strict=True):
                add(left, right)
            for left, right in zip(end[:-1], start[1:], strict=True):
                assert sent[left] == right
                add(left, right)
            a, z = sent[start[0]], sent[end[-1]]
            add(start[0], a, -1)
            add(end[-1], z)
            assert (a, z) == ((receiver, first+shift+flip), (receiver, first+shift+1-flip))
            assert {key: value for key, value in total.items() if value} == {a: -1, z: 1}


def consecutive(book, credit):
    positions = [i for i, op in enumerate(book) if op >= 3]
    i = positions[credit-1]
    return (positions[credit] == i+1 and i > 0 and book[i-1] < 3 and book[i+2] < 3)


def score(data, mask, c, z):
    assert set(data) == set(product((0, 1), repeat=2))
    initial = data[0, 0][0]
    legs = PR["BASE"]["PATTERN"]["contacts"](initial)
    assert (c, z) in legs[B, Z] and (z, c+1) in legs[Z, B]
    shifted = marks_count = contacts = 0
    for (u, b), (books, marks) in data.items():
        assert all(books[h] == initial[h] for h in books if h not in (U, B))
        assert marks[0] == data[u, 0][1][0] and marks[1] == data[0, b][1][1]
        legs = PR["BASE"]["PATTERN"]["contacts"](books)
        if mask == 28:
            signed_loops(books, u, b)
        for k in (24, 36):
            r, s = c+6+k, z+5+k
            assert consecutive(books[U], s-1) and consecutive(books[B], r+2)
            at_u = marks[0][s-2:s]
            at_b = marks[1][r+1:r+3]
            assert at_u == [r-3*u, r] and at_b == [s+2*b, s+2]
            # Earlier direct payment in the enclosing interval comparison.
            assert (s-2, r-1-b) in legs[U, B]
            assert (r, s-1+u) in legs[B, U]
            assert (s+1, r+2+b) in legs[Z, B]
            assert (s+2, r+3-b) in legs[U, B]
            shifted += int(at_u[0] == r) + int(at_b[0] == s+2)
            marks_count += 2
            contacts += 3
    assert (marks_count, shifted, contacts) == (16, 8, 24)
    return marks_count, shifted, contacts
