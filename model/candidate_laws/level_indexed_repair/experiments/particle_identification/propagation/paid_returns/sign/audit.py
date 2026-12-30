"""Audit the observer reports without the native library."""

from collections import Counter
import gzip
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
runs = run_path(str(HERE / "runs.py"))
reader = runs["reader"]
prices = run_path(str(HERE / "meter.py"))
G, H, X, Y, J, W, F, T, R = (runs[name] for name in "GHXYJWFTR")
LINE = runs["LINE"]
CUTS = {J: 63, W: 66, F: 69, T: 72, R: 75}
CREDITS = {J: 30, W: 33, F: 33, T: 36, R: 36}


def reading(book, cut, credit):
    """Count positive replies up to the following first issue."""
    assert sum((b & 7) >= 3 for b in book[:cut]) == credit
    end = next(i for i in range(cut, len(book)) if (book[i] & 7) < 3)
    assert 1 <= end - cut <= 3
    return end - cut


def match(a, books, u, offers, stop, use):
    """At least one actual return dates a group even after just two offers."""
    returned = []
    for i in range(offers, stop):
        v, entry = reader["contact"](a, books, u, i, use)
        start, _, payments = reader["answer"](a, books, v, entry, use)
        if u in payments:
            target, j = reader["contact"](a, books, v, start + payments.index(u), use)
            assert target == u
            returned.append(j)
    first, end, jobs = reader["answer"](a, books, u, stop, use)
    assert returned and all(stop <= j < first for j in returned)
    slots = [(b & 7) - 3 for b in books[u][stop:first]]
    assert len(set(slots)) == len(slots) and all(0 <= j < 3 for j in slots)
    for i in range(first, end):
        reader["contact"](a, books, u, i, use)
    return {int(a.priority[u, j]) for j in slots}, jobs


def on_line(a, books):
    """Read each station first, then compare its offers with the next station."""
    use = dict.fromkeys(books, 0)
    rows, prior = {}, {}
    for u in (W, F, T, R):
        cut = CUTS[u]
        n = reading(books[u], cut, CREDITS[u])
        payers, jobs, links = reader["volley"](a, books, u, cut, use)
        assert len(payers) == n
        if prior:
            assert prior[u] == (cut - 3, cut)
        rows[u] = (set(payers), jobs, links)
        prior = links
    return rows, use


def mixed(groups):
    """Ordered comparison of neither, B only, A only and both."""
    transfers = Counter()
    for jobs, sign in zip(groups, (1, -1, -1, 1), strict=True):
        assert len(jobs) == len(set(jobs))
        for target in jobs:
            transfers[target] += sign
    return {v: n for v, n in transfers.items() if n}


def joint(raw):
    results, partial, opened = {}, {}, {}
    for d, a, books in runs["unpack"](raw):
        seed, reverse, sw, st, left, right = d
        key = seed, reverse, sw, st
        rows, use = on_line(a, books)
        received, jobs, links = reader["volley"](a, books, J, 63, use, minimum=1)
        assert len(received) == reading(books[J], 63, 30)
        assert links[W] == (63, 66)
        assert set(a.near[J]) - set(received) == {u for u, bit in ((X, left), (Y, right)) if bit}
        assert rows[W][2][J] == (63 + len(received), 63 + 2 * len(received))
        outbound = {J: jobs}
        for prev, u in zip((J, W, F, T), (W, F, T, R), strict=True):
            payers, next_jobs, _ = rows[u]
            assert set(a.near[u]) - payers == (set() if u in outbound[prev] else {prev})
            outbound[u] = next_jobs
        for u, stop in CUTS.items():
            assert opened.setdefault((key, u), books[u][:stop]) == books[u][:stop]
        # Include the compensating positive change in the audit.
        paid, out = match(a, books, Y, *links[Y], use)
        assert set(a.near[Y]) - paid == (set() if Y in jobs else {J})
        outbound[Y] = out
        partial.setdefault(key, []).append(outbound)
    for key, group in partial.items():
        results[key] = {u: mixed(row[u] for row in group) for u in (J, Y, W, F, T, R)}
    return results


def early(raw):
    saved = {}
    for d, a, books in runs["unpack"](raw, runs["early_designs"], runs["early_opening"]):
        seed, reverse, name = d
        rows, use = on_line(a, books)
        first, jobs, links = reader["volley"](a, books, J, 57, use)
        assert len(first) == reading(books[J], 57, 27)
        early_loss = name in ("early", "reserve")
        assert set(a.near[J]) - set(first) == ({X} if early_loss else set())
        assert (Y not in jobs) == early_loss
        # The three offers at Y include the return just tested at J.
        at_y, y_jobs, witnesses = reader["volley"](a, books, Y, 57, use)
        assert links[Y] == (54, 57)
        assert witnesses[J] == (57 + len(first), 57 + 2 * len(first))
        missing = {J} if early_loss else {H} if name == "both" else set()
        assert set(a.near[Y]) - set(at_y) == missing
        assert (J not in y_jobs) == (name in ("early", "both"))
        at_j, paid = match(a, books, J, *witnesses[J], use)
        missing = {"early": {Y}, "both": {X, Y}}.get(name, set())
        assert set(a.near[J]) - at_j == missing
        start = witnesses[J][1] + len(at_j)
        assert rows[W][2][J] == (start, start + len(paid))
        assert (W not in paid) == bool(missing)
        for previous, u in zip((J, W, F, T), (W, F, T, R), strict=True):
            assert set(a.near[u]) - rows[u][0] == ({previous} if missing else set())
        saved[seed, reverse, name] = books
    shared = {}
    for seed, reverse, name in saved:
        if name != "both":
            continue
        x, y = saved[seed, reverse, name], saved[seed, reverse, "early"]
        common = {u: prefix(x[u], y[u]) for u in LINE}
        assert common[J] < CUTS[J]
        assert all(common[u] >= CUTS[u] + 4 for u in LINE[1:])
        shared[seed, reverse] = tuple(common.values())
    return shared


def swaps(raw):
    """Retrospective order check at J. Read the actual paired originals."""
    cases = {}
    for trial, a, books in runs["unpack"](raw):
        seed, reverse, *settings = trial
        if seed != 108142 or settings != [1, 1, 0, 0]:
            continue
        book = books[J]
        use = dict.fromkeys(books, 0)
        for i in (69, 73, 123):
            assert book[i - 1] & 7 < 3 and book[i + 2] & 7 < 3
            credit = sum(w & 7 >= 3 for w in book[:i])
            receipts = []
            for j in (i, i + 1):
                slot = (book[j] & 7) - 3
                assert 0 <= slot < 3
                u = int(a.priority[J, slot])
                door = list(a.near[u]).index(J)
                k = sum(w & 7 == slot + 3 for w in book[:j])
                original = [n for n, w in enumerate(books[u]) if w & 7 == door][k]
                assert reader["contact"](a, books, u, original, use) == (J, j)
                receipts.append((u, original, book[j] >> 3))
            begin, end, _ = reader["answer"](a, books, J, i, use)
            assert begin == i + 2
            for n in range(begin, end):
                reader["contact"](a, books, J, n, use)
            if reverse:
                receipts.reverse()
            row = receipts, book[begin:end]
            assert cases.setdefault(credit, row) == row
    return cases


def prefix(x, y):
    return next((i for i in range(min(len(x), len(y))) if x[i] != y[i]), min(len(x), len(y)))


def predict(book, doors):
    """Predict from R, stopping at its first issue after the three offers."""
    n = reading(book, 75, 36)
    assert n in (2, 3) and sorted(b & 7 for b in book[72:75]) == [0, 1, 2]
    assert book[75 + n] & 7 == book[72] & 7
    return int(doors[book[74] & 7]) if n == 2 else None


def signed(a, u, book, end, q):
    """Reconstruct the register's stock and hand contribution from its prices."""
    n = int(a.stock[u])
    h = next(w & 7 for w in book[:end] if (w & 7) < 3)
    for entry in book[:end]:
        code = entry & 7
        if code < 3:
            assert h == code and n >= 2
            n -= 1
            h = (h + 1) % 3
        else:
            assert 3 <= code <= 5
            n += 1
    return (n*q[u] + sum(q[u] - q[int(v)] for v in a.near[u, :h])) % 3


def exits(raw):
    counts, ties, prefixes, pairs = Counter(), {}, {}, {}
    q = prices["meter"](1, 1)
    assert [q[u] for u in (X, Y, *LINE, 4915, 4913)] == [1]*7 + [2, 0]
    for d, a, books in runs["unpack"](raw, runs["exit_designs"], runs["exit_opening"]):
        seed, first, name = d
        lost = predict(books[R], a.near[R])
        rows, use = on_line(a, books)
        payers, jobs, offers = rows[R]
        # All readings up to the second return match. The third receipt differs.
        book = books[R]
        assert prefixes.setdefault((seed, first), book[:77]) == book[:77]
        i = 75 + len(payers)
        work = book[i:i+len(jobs)]
        assert [x & 7 for x in work] == [(first+j) % 3 for j in range(len(jobs))]
        assert pairs.setdefault((seed, first), work[:2]) == work[:2]
        assert set(a.near[R]) - set(jobs) == ({lost} if lost is not None else set())
        assert (lost is not None) == (name in ("both", "early"))
        before = signed(a, R, books[R], 75, q)
        after = signed(a, R, books[R], 75 + len(payers) + len(jobs), q)
        residue = (after - before) % 3
        recipient = 0
        for u in a.near[R]:
            u = int(u)
            lo, stop = offers[u]
            if u == T:
                assert stop == CUTS[T] + 2 * len(rows[T][0])
            else:
                assert stop == 78 and reading(books[u], stop, 39) in (2, 3)
            returned, _ = match(a, books, u, lo, stop, use)
            assert set(a.near[u]) - returned == ({R} if lost == u else set())
            delta = signed(a, u, books[u], stop + len(returned), q) - signed(a, u, books[u], stop, q)
            assert delta % 3 == (-q[u] if lost == u else 0) % 3
            recipient += delta % 3
            if name in ("early", "both"):
                key = seed, first, u
                b = books[u][:stop + len(returned) + 1]
                assert ties.setdefault(key, b) == b
        assert (residue + recipient) % 3 == (2 if lost is not None else 0)
        counts[lost, residue, recipient] += 1
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for name, check in (("sign", joint), ("early", early), ("exit", exits)):
        print(name, check(gzip.decompress((HERE / (name + ".json.gz")).read_bytes())))
