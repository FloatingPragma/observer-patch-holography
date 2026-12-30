"""Audit the four-group count prediction, including its shared error."""

from hashlib import sha256
from itertools import product
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
proof = run_path(str(HERE / "packing.py"))
routes = proof["routes"]
ARCHIVE = HERE / "late.json.gz"
FRESH = ((0, 3, 1), (1, 1, 1), (2, 2, 1), (0, 1, 1))
READERS = dict(zip(routes["PATH"][-3:], routes["CREDITS"][-3:], strict=True))
TABLE = {"2": 1, "32": 2, "3332": 0, "3333": 2}


def decode(book, credit):
    """Stop as soon as the counts identify a setting or leave the table."""
    k = 2 * credit + 3
    assert sum((x & 7) >= 3 for x in book[:k]) == credit
    assert sorted(x & 7 for x in book[k-3:k]) == [0, 1, 2]
    code = ""
    for _ in range(4):
        n = 0
        while k + n < len(book) and (book[k+n] & 7) >= 3:
            n += 1
        if n not in (2, 3) or k + 2*n > len(book):
            return None
        assert all((x & 7) < 3 for x in book[k+n:k+2*n])
        k += 2 * n
        code += str(n)
        if code in TABLE:
            return TABLE[code]
    return None


def opening(triple, skip, reverse):
    a = routes["runs"]["opening"](7133, skip, reverse, False)
    a.hand[7134], a.stock[7129], a.hand[7106] = triple
    return a


def designs():
    return product(FRESH, (7108, 7122, 7134), (False, True))


def capture(a, reverse):
    bank = routes["runs"]["Settlement"](a).advance(reverse=reverse)
    assert bank.settled
    return bank.fingerprint(), {str(u): bank.words(u)[:900].tobytes().hex()
                                for u in (7133, *READERS)}


def acquire():
    assert routes["runs"]["VERSION"] == "level_indexed_repair/0.1"
    for triple, skip, reverse in designs():
        a = opening(triple, skip, reverse)
        sample = capture(a, False)
        assert capture(a, True) == sample
        yield [triple, skip, reverse], sample


def compare(raw):
    misses = []
    for (design, (digest, words)), expected in zip(json.loads(raw), designs(), strict=True):
        triple, skip, reverse = design
        assert (tuple(triple), skip, reverse) == expected
        assert len(bytes.fromhex(digest)) == 32
        books = {int(k): bytes.fromhex(v) for k, v in words.items()}
        assert sorted(books) == sorted([7133, *READERS])
        assert all(len(b) == 900 for b in books.values())
        guesses = {u: decode(books[u], c) for u, c in READERS.items()}
        actual = next(x & 7 for x in books[7133] if x & 7 < 3)
        assert actual == opening(triple, skip, reverse).hand[7133]
        for u, value in guesses.items():
            if value != actual:
                misses.append((expected, u, value, actual))
    return misses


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
