"""Two disjoint reports of the source choice on new complete spheres."""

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
late = run_path(str(HERE / "late.py"))
proof = late["proof"]
whole = proof["trial"]["whole"]
reader = proof["trial"]["test"]["reader"]
routes = late["routes"]
ARCHIVE = HERE / "witness.json.gz"
TRIALS = {92178: (0, 1, 1), 92179: (1, 3, 2)}
TARGETS = (7108, 7122, 7134)


def region(cut):
    fixed = np.zeros(cut.sink + 1, bool)
    fixed[sorted(set(routes["sites"](cut)) - {7122})] = True
    for _ in range(12):
        fixed |= cut.active & fixed[cut.near].any(axis=1)
    ids = np.flatnonzero(fixed)
    assert len(ids) == 400
    assert {7133, 7134, 7106}.issubset(ids)
    return ids


def prepare(seed, skip):
    cut = late["opening"](TRIALS[seed], skip, False)
    ids = region(cut)
    a = whole["complete"](6, seed)
    a.hand[ids] = cut.hand[ids]
    a.stock[7129] = cut.stock[7129]
    return a


def acquire():
    assert routes["runs"]["VERSION"] == "level_indexed_repair/0.1"
    for seed, skip in product(TRIALS, TARGETS):
        a = prepare(seed, skip)
        sample = whole["capture"](a, False)
        assert whole["capture"](a, True) == sample
        print(seed, skip, sample[1], flush=True)
        yield [seed, skip], sample


def report(book, credit):
    """Count the next replies after three offers. Require the following issues."""
    k = 2 * credit + 3
    assert sum((w & 7) >= 3 for w in book[:k]) == credit
    assert sorted(w & 7 for w in book[k-3:k]) == [0, 1, 2]
    n = 0
    while k + n < len(book) and (book[k+n] & 7) >= 3:
        n += 1
    assert n in (2, 3) and k + 2 * n <= len(book)
    assert all((w & 7) < 3 for w in book[k+n:k+2*n])
    slots = {(w & 7) - 3 for w in book[k:k+n]}
    assert len(slots) == n and slots <= {0, 1, 2}
    return slots


def payer(book, slot):
    choice = late["decode"](book, 411)
    if choice == 0 and slot not in report(book, 420):
        return 2
    return choice


def paired(book, credit, bypass):
    choice = late["decode"](book, credit)
    if choice == 0 and len(report(bypass, 420)) == 2:
        return 2
    return choice


def forecasts(books, priority):
    slot = list(priority).index(7104)
    return (payer(books[6945], slot), paired(books[2752], 415, books[7106]),
            paired(books[2759], 408, books[7106]))


def enclose(a):
    need = {u: 2 * c + 3 + 24 for u, c in late["READERS"].items()}
    need[7106] = 849
    return proof["predict"](a, need, fixed=region(a))


def certify():
    """Identify any misses in the complete-sphere comparison."""
    counts = Counter()
    misses = []
    for triple in product(range(3), range(1, 5), range(3)):
        for skip in TARGETS:
            a = late["opening"](triple, skip, False)
            words = enclose(a)
            actual = int(a.hand[7133])
            base = tuple(late["decode"](words[u], c) for u, c in late["READERS"].items())
            revised = forecasts(words, a.priority[6945])
            counts[actual] += 1
            if base != (actual,) * 3 or revised != (actual,) * 3:
                misses.append((triple, skip, actual, base, revised))
    return counts, misses


def confirm(a, books):
    """Match both ends of all offers and replies used in either prediction."""
    use = dict.fromkeys(books, 0)
    for u, c in [*late["READERS"].items(), (7106, 420)]:
        for i in range(1 if u == 7106 else 4):
            credit = c + 3 * i
            paid, jobs, _ = reader["volley"](a, books, u, 2 * credit + 3, use)
            slots = report(books[u], credit)
            assert set(paid) == {a.priority[u, j] for j in slots}
            assert len(jobs) == len(slots)
            if len(slots) == 2:
                break
    assert use[7133] == 0


def compare(raw):
    results = {}
    saved = {}
    trials = product(TRIALS, TARGETS)
    for (design, (digest, size, payload)), expected in zip(json.loads(raw), trials, strict=True):
        assert tuple(design) == expected and len(bytes.fromhex(digest)) == 32
        assert 0 < size <= 1_000_000_000
        a = prepare(*expected)
        books = {int(u): bytes.fromhex(b) for u, b in payload.items()}
        assert sorted(books) == routes["sites"](a)
        assert all(len(b) == 900 for b in books.values())
        reports = forecasts(books, a.priority[6945])
        confirm(a, books)
        cut = late["opening"](TRIALS[design[0]], design[1], False)
        for u, prefix in enclose(cut).items():
            assert np.array_equal(a.priority[u], cut.priority[u])
            assert bytes(x & 7 for x in books[u][:len(prefix)]) == prefix
        first = next(w & 7 for w in books[7133] if w & 7 < 3)
        assert first == a.hand[7133]
        results[expected] = first, reports
        saved[expected] = books
    return results, saved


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
    print(sha256(raw).hexdigest(), compare(raw)[0])
    print(certify())
