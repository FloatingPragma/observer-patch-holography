"""What the two clock comparisons say about a returning pair."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "circuit_run.py"))
BOOK = run_path(str(HERE / "transfer.py"))
RADAR = run_path(str(HERE / "radar.py"))
A, B, C = LAB["A"], LAB["B"], LAB["C"]
ONE = "95faa3fe405b3a31144d85f61307d92c269f0cc7fb4ac2db9e2b76182f70c063"
TRAIN = "a12b0fa64723095cd07c83d47348021f94b432818ac389cc4839e2343a351e38"


def records(train):
    raw = gzip.decompress(LAB["TRAIN" if train else "FILE"].read_bytes())
    assert sha256(raw).hexdigest() == (TRAIN if train else ONE)
    for record, design in zip(json.loads(raw), LAB["trials"](train), strict=True):
        given, logs, marks, wide = record
        assert tuple(given) == design
        level, rot, desc, j, q = design
        _, sites, keep, _, offset = LAB["panel"](level, rot, False)
        words = dict(zip(keep, logs, strict=True))
        books = {}
        for x, word in words.items():
            h = sites[x]
            ops = bytes(b & 7 for b in bytes.fromhex(word))
            books[x] = tuple(BOOK["READ"]["READ"]["decode"](h, offset[h], desc, ops.hex()))
        pairs = []
        for (fingerprint, dates), other, ref in zip(marks, wide, (A, C), strict=True):
            assert len(bytes.fromhex(fingerprint)) == len(bytes.fromhex(other)) == 32
            assert level == 202 or fingerprint == other
            for x, seq in zip((ref, B), dates, strict=True):
                assert len(seq) == sum(op >= 3 for op in books[x])
                assert seq == sorted(seq)
            pairs.append([(x, words[x], seq) for x, seq in zip((ref, B), dates, strict=True)])
        yield design, books, pairs


def reports(book):
    """Three distinct payers, with the following issue present in the book."""
    return {c for c, word in BOOK["closed"](book) if word == "012"}


def audit(train=False):
    stats = Counter()
    blanks = {}
    for (level, rot, desc, j, q), books, (ab, cb) in records(train):
        at_a, at_b, at_c = (reports(books[x]) for x in (A, B, C))
        word = q & 15 if train else ((1 << j) if q % 4 == 3 else 0)
        fixed = bool(q & (16 if train else 4))
        if not train and q == 4:
            blanks[level, rot, desc, j] = books[C], ab, cb
        if not train and q == 7:
            at_rest, plain_ab, plain_cb = blanks.pop((level, rot, desc, j))
            assert books[C] == at_rest
            stats[level, "same C marks"] += int(plain_cb[0][2] == cb[0][2])
            stats[level, "blanks"] += 1
        for x in (A, B, C):
            assert max(dict(BOOK["closed"](books[x]))) >= 27
        for k in range(1, 10):
            c = 3*k
            a, b, s = c in at_a, c in at_b, c in at_c
            expected = (bool(word >> ((k-1) % 4) & 1), bool(word >> ((k-2) % 4) & 1), fixed)
            hit = (a, b, s) == expected
            stats[level, "checks"] += 1
            stats[level, "schedule"] += int(hit)
            stats[level, "miss", c] += int(not hit)
            if level == 202 or c <= 12:
                assert hit
            # Only A's received mark enters this detector.
            alarm = ab[0][2][c-1] >= c
            stats[level, "alarm", alarm, a, b] += 1
            if alarm != (b and not a):
                assert train and level == 5 and c == 18 and b and not a and not alarm
                assert dict(BOOK["closed"](books[A]))[17] == "01"
                stats[level, "exceptions"] += 1
            if not train and a and c+12 in at_a:
                assert c+3 in at_b
                stats[level, "return"] += 1
                for u, i, v, h in ((A, c, B, c+3), (B, c+3, A, c+12)):
                    assert BOOK["READ"]["reaches"](books, u, i, v, h)
            if b and s:
                forward, _, end = RADAR["read"](cb, c)
                stats[level, "forward", c-forward] += 1
                if not train:
                    assert RADAR["read"](plain_cb, c)[::2] == (forward, end)
                    assert RADAR["read"](plain_ab, c)[::2] != RADAR["read"](ab, c)[::2]
                if end is None:
                    stats[level, "censored"] += 1
                else:
                    stats[level, "lag", end-c] += 1
                if not train and c+12 in at_b:
                    next_end = RADAR["read"](cb, c+12)[2]
                    if next_end is not None:
                        assert end is not None
                        ticks = len([h for h in at_c if end < h <= next_end])
                        stats[level, "timed", ticks] += 1
    assert not blanks
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for train in (False, True):
        for key, n in sorted(audit(train).items()):
            print("train" if train else "single", key, n)
