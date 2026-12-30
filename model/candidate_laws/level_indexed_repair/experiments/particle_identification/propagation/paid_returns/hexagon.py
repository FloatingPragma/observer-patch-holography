"""Direct replies on two hexagons around ordinary collectors."""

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
joint = run_path(str(HERE / "joint.py"))
reader = joint["reader"]
whole = joint["whole"]
proof = joint["proof"]
ARCHIVE = HERE / "hexagon.json.gz"
# Collector home, G, H, X, Y, W, F, first door of W, fresh background.
RINGS = {5474: (2709, 5484, 5434, 5497, 5429, 5479, 5472, 0, 92181),
         2704: (3480, 7008, 2760, 6921, 2801, 2711, 2708, 2, 92182)}


def designs():
    for g, h in product((0, 1), (1, 2)):
        yield 5474, g, h, 0, 1, 0, 1
    yield 5474, 0, 1, 0, 1, 0, 4
    for stock in (1, 4):
        yield 2704, 0, 1, 0, 1, 0, stock


def set_doors(a, design):
    v, first, second, left, right, phase, stock = design
    home, g, h, x, y, w, f, hand, _ = RINGS[v]
    assert not a.active[2 * home:2 * home + 2].any()
    assert a.near[g, 0] == a.near[h, 2] == a.sink
    assert a.near[g, 2] == x and a.near[h, 0] == y
    assert a.near[x, 2] == a.near[y, 0] == v
    assert list(a.near[v]) == [x, w, y] and a.near[w, (hand-1) % 3] == f
    ids = [g, h, x, y, v, w]
    a.hand[ids] = first, second, left, right, phase, hand
    a.stock[w] = stock
    return ids


def prepare(design):
    a = whole["complete"](6, RINGS[design[0]][-1])
    set_doors(a, design)
    return a


def sites(a, v):
    _, g, h, x, y, w, f, _, _ = RINGS[v]
    return joint["runs"]["recipients"](a, [v, w, f, x, y])


def capture(a, v, reverse):
    bank = joint["runs"]["Settlement"](a).advance(reverse=reverse)
    assert bank.settled
    return (bank.fingerprint(), len(bank.tape),
            {str(u): bank.words(u)[:96].tobytes().hex() for u in sites(a, v)})


def acquire():
    assert joint["runs"]["VERSION"] == "level_indexed_repair/0.1"
    for design in designs():
        a = prepare(design)
        sample = capture(a, design[0], False)
        assert capture(a, design[0], True) == sample
        print(design, sample[1], flush=True)
        yield design, sample


def forecast(design):
    v, g, h, x, y, phase, stock = design
    _, _, _, left, right, _, _, _, _ = RINGS[v]
    lost = set()
    if g == x == 0:
        lost.add(left)
    if h == y == 1:
        lost.add(right)
    both = len(lost) == 2
    active = (both, False, bool(lost))[phase]
    return frozenset(lost), 3 - active, 3 - (active and stock == 1)


def report(books, v, priority):
    _, _, _, _, _, w, f, _, _ = RINGS[v]
    count = joint["replies"](books[v], 30, 33)
    paid = {int(priority[(b & 7) - 3]) for b in books[v][63:63 + count]}
    return (frozenset(map(int, priority)) - paid, joint["replies"](books[w], 33, 33),
            joint["replies"](books[f], 33, 36))


def certify():
    a = joint["runs"]["window"](False)
    counts, misses = Counter(), []
    for v in RINGS:
        _, _, _, _, _, w, f, _, _ = RINGS[v]
        for design in product((v,), range(3), range(3), range(3), range(3), range(3), (1, 4)):
            ids = set_doors(a, design)
            for door in range(3):
                a.hand[f] = door
                # The appointments precede the answers. Let the law close each group.
                need = {v: 63, w: 66, f: 69}
                books = proof["predict"](a, need, fixed=[*ids, f], next_response=True)
                actual = report(books, v, a.priority[v])
                if actual != forecast(design):
                    misses.append((design, door, actual))
                counts[v, actual[1], actual[2]] += 1
        a.stock[w] = 4
    return counts, misses


def confirm(a, books, v):
    _, g, h, x, y, w, f, _, _ = RINGS[v]
    use = dict.fromkeys(books, 0)
    paid, jobs, targets = reader["volley"](a, books, v, 63, use, minimum=1)
    assert w in paid and len(paid) == len(jobs)
    assert targets[w] == (63, 66)
    at_w, worked, calls = reader["volley"](a, books, w, 66, use)
    assert calls[v] == (63 + len(paid), 63 + 2 * len(paid))
    assert set(a.near[w]) - set(at_w) == (set() if w in jobs else {v})
    assert calls[f] == (66, 69)
    at_f, _, after = reader["volley"](a, books, f, 69, use)
    assert after[w] == (66 + len(at_w), 66 + len(at_w) + len(worked))
    assert set(a.near[f]) - set(at_f) == (set() if f in worked else {w})
    # X and Y each have a positive sequence of ten returns after
    # their first three offers. Verify the three spent spares.
    for u, gate in ((x, g), (y, h)):
        assert sorted(b & 7 for b in books[u][:3]) == [3, 4, 5]
        cut = 6
        missed = []
        for i in range(1, 11):
            payers, purchases, _ = reader["volley"](a, books, u, cut, use)
            assert set(payers) == set(a.near[u]) - ({gate} if gate not in payers else set())
            if gate not in payers:
                missed.append(i)
            assert len(purchases) == (2 if len(missed) == 4 else 3)
            cut += len(payers)
            if i == 10:
                assert targets[u] == (cut, cut + len(purchases))
            cut += len(purchases)
        first = (int(a.hand[gate]) - 1 - list(a.near[gate]).index(u)) % 3 + 1
        assert missed == list(range(first, 11, 3))
    return use


def compare(raw):
    results = {}
    prefixes = {}
    for (design, (digest, size, payload)), expected in zip(json.loads(raw), designs(), strict=True):
        assert tuple(design) == expected and len(bytes.fromhex(digest)) == 32
        assert 0 < size <= 1_000_000_000
        v = design[0]
        _, g, h, x, y, w, f, _, _ = RINGS[v]
        a = prepare(expected)
        books = {int(u): bytes.fromhex(b) for u, b in payload.items()}
        assert sorted(books) == sites(a, v) and all(len(b) == 96 for b in books.values())
        actual = report(books, v, a.priority[v])
        confirm(a, books, v)
        for u, k in ((v, 63), (w, 66), (f, 69)):
            assert prefixes.setdefault((v, u), books[u][:k]) == books[u][:k]
        for u in (g, h, x, y, v, w):
            assert next(b & 7 for b in books[u] if b & 7 < 3) == a.hand[u]
        results[expected] = actual
    return results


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
    print(certify())
