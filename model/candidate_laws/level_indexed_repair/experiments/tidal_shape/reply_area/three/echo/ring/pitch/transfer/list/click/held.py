"""Score a fresh prediction using one 8 book at a time, then unlock the grant lists."""

from gzip import decompress
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
NEW = run_path(str(HERE / "follow.py"))
READ = run_path(str(HERE / "check.py"))
START = 66
LAGS = (4, 40, 80, 160, 240, 320)
LIST = "af9ad27a4b24d31138f00f41afa2345aa906961f2097c79678cf431c6d5c4d85"
BITS = "6e988eabb395f6cfe797ec86a9cd3b93dec6d0c90c4194540e75311b89e58421"
RAW = "3a8103ae441d2522e4db6ad0260605fec2cecc456fe30d036d55da06828522b5"


def score(block):
    # A ratio of pooled counts. Each list is one cluster for the error.
    table = {}
    for gap in LAGS:
        counts = []
        for b in block:
            marks = [i for i in range(len(b) - max(LAGS)) if b[i]]
            counts.append((len(marks), sum(b[i + gap] for i in marks)))
        total, hits = map(sum, zip(*counts, strict=True))
        p = hits / total
        n = len(counts)
        se = sqrt(n / (n - 1) * sum((a - p * b) ** 2 for b, a in counts)) / total
        table[gap] = (hits, total, p, se)
    return table


def verify():
    raw = decompress(NEW["BOOK"].read_bytes())
    assert sha256(raw).hexdigest() == RAW
    books = json.loads(raw)
    row = run_path(str(HERE.parent / "check.py"))["setup"](False)
    measured = {}
    for q in (2, 4):
        assert len(books[str(q)]) == NEW["COUNT"]
        measured[q] = [
            READ["clicks"](b, row, NEW["LENGTH"])[START - 1 :] for b in books[str(q)]
        ]
    allbits = b"".join(b for block in measured.values() for b in block)
    assert sha256(allbits).hexdigest() == BITS
    assert NEW["freeze"]() == (LIST, BITS)
    for q, block in measured.items():
        for i, obs in enumerate(block):
            assert obs == READ["forecast"](NEW["tickets"](q, i))
    return {q: score(block) for q, block in measured.items()}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for q, table in verify().items():
        for gap, (hits, total, p, se) in table.items():
            print(
                q,
                gap,
                hits,
                total,
                round(p, 6),
                round(se, 6),
                float(READ["return_chance"](gap, q)),
            )
