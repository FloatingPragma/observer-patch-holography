"""Two incoming shortages, a calibrated junction and two local replies."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
proof = run_path(str(HERE / "packing.py"))
whole = proof["trial"]["whole"]
reader = proof["trial"]["test"]["reader"]
runs = reader["runs"]
ARCHIVE = HERE / "joint.json.gz"
PANELS = {5374: (5371, 5373, 5369, 5356, 90), 1070: (1067, 1069, 1065, 1128, 87)}


def designs():
    for x, y in product((0, 2), repeat=2):
        yield 5374, x, y, 1, 1, False, True
    yield 5374, 2, 2, 1, 4, False, True
    yield from product(PANELS, range(3), range(3), range(3), (1, 2, 4), (False, True), (False,))


def sites(a, v):
    _, _, w, f, _ = PANELS[v]
    return runs["recipients"](a, [v, w, f])


def region(cut, v):
    fixed = np.zeros(cut.sink + 1, bool)
    fixed[sites(cut, v)] = True
    for _ in range(12):
        fixed |= cut.active & fixed[cut.near].any(axis=1)
    return np.flatnonzero(fixed)


def prepare(design):
    v, first, second, phase, stock, reverse, full = design
    x, y, w, f, _ = PANELS[v]
    a = runs["window"](reverse)
    assert list(a.near[v]) == [x, y, w]
    assert list(a.hand[[x, y, v, w]]) == [2, 2, 1, 1]
    assert (a.near[[x, y, w], 1] == v).all() and a.near[w, 0] == f
    a.hand[[x, y, v]] = first, second, phase
    a.stock[w] = stock
    if not full:
        return a
    assert not reverse
    live = whole["complete"](6, 92180)
    fixed = region(a, v)
    live.hand[fixed] = a.hand[fixed]
    live.stock[w] = stock
    return live


def capture(a, v, reverse):
    bank = runs["Settlement"](a).advance(reverse=reverse)
    assert bank.settled
    return (bank.fingerprint(), len(bank.tape),
            {str(u): bank.words(u)[:216].tobytes().hex() for u in sites(a, v)})


def acquire():
    assert runs["VERSION"] == "level_indexed_repair/0.1"
    for design in designs():
        a = prepare(design)
        sample = capture(a, design[0], False)
        assert capture(a, design[0], True) == sample
        if design[-1]:
            print(design, sample[1], flush=True)
        yield design, sample


def replies(book, credit, issued):
    """Only the observer's own book and its local appointment enter."""
    cut = credit + issued
    assert sum((w & 7) >= 3 for w in book[:cut]) == credit
    assert sorted(w & 7 for w in book[cut-3:cut]) == [0, 1, 2]
    first = next(j for j in range(cut, len(book)) if (book[j] & 7) < 3)
    assert 1 <= first - cut <= 3
    return first - cut


def observe(a, books, v):
    x, y, w, f, c = PANELS[v]
    # Two local readings before the checks against other books.
    near = replies(books[w], c, c)
    far = replies(books[f], c, c + 3)
    income = replies(books[v], c - 3, c)
    use = dict.fromkeys(books, 0)
    paid, jobs, targets = reader["volley"](a, books, v, 2*c - 3, use, minimum=1)
    assert len(paid) == len(jobs) == income and w in paid
    for u in (x, y):
        start, stop = targets[u]
        assert stop - start in (2, 3)
        before = bytes(b & 7 for b in books[u][:stop])
        # Every earlier group of purchases filled all three doors.
        burst = 0
        for op in before[:start]:
            if op < 3:
                burst += 1
            elif burst:
                assert burst == 3
                burst = 0
        assert burst == 0
        assert (u not in paid) == (stop - start == 2 and before[start] == 2)
    assert targets[w] == (2*c - 3, 2*c)
    at_w, bought, next_groups = reader["volley"](a, books, w, 2*c, use)
    assert len(at_w) == near and next_groups[v] == (2*c - 3 + income, 2*c - 3 + 2*income)
    assert set(a.near[w]) - set(at_w) == (set() if w in jobs else {v})
    assert next_groups[f] == (2*c, 2*c + 3)
    at_f, _, after = reader["volley"](a, books, f, 2*c + 3, use)
    assert len(at_f) == far and after[w] == (2*c + near, 2*c + near + len(bought))
    assert set(a.near[f]) - set(at_f) == (set() if f in bought else {w})
    assert len(bought) == min(3, a.stock[w] - 1 + near)
    return (income, near, far), use, tuple(targets[u][1] - targets[u][0] for u in (x, y))


def forecast(design):
    v, first, second, phase, stock, _, _ = design
    losses = int(first == 2) + int(second == 2)
    detected = (losses >= 1, losses == 2, False)[phase]
    return 3 - losses, 3 - detected, 3 - (detected and stock == 1)


def compare(raw, *, enclose=True):
    counts, misses, prefixes, unresolved = Counter(), [], {}, Counter()
    for (design, (digest, size, payload)), expected in zip(json.loads(raw), designs(), strict=True):
        assert tuple(design) == expected and len(bytes.fromhex(digest)) == 32
        assert 0 < size <= 1_000_000_000
        v, _, _, phase, stock, reverse, full = expected
        _, _, w, f, c = PANELS[v]
        a = prepare(expected)
        books = {int(u): bytes.fromhex(b) for u, b in payload.items()}
        assert sorted(books) == sites(a, v) and all(len(b) == 216 for b in books.values())
        actual, use, widths = observe(a, books, v)
        counts[full, widths] += 1
        if actual != forecast(expected):
            misses.append((expected, actual))
        for u, end in ((w, 2*c), (f, 2*c + 3)):
            key = v, phase, stock, reverse, full, u
            prefix = books[u][:end]
            assert prefixes.setdefault(key, prefix) == prefix
        if enclose and not reverse and not full:
            assert min(use.values()) > 0
            try:
                bounds = proof["predict"](a, use, fixed=region(a, v))
            except proof["Unresolved"]:
                unresolved[v] += 1
                continue
            for u, book in bounds.items():
                assert book == bytes(b & 7 for b in books[u][:len(book)])
    return counts, misses, unresolved


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--read"]):
        raise SystemExit("Use assertions and --read, no arguments to replay or --record once.")
    if "--read" not in sys.argv:
        raw = json.dumps(list(acquire()), separators=(",", ":")).encode()
        if "--record" in sys.argv:
            with ARCHIVE.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    raw = gzip.decompress(ARCHIVE.read_bytes())
    print(sha256(raw).hexdigest(), compare(raw))
