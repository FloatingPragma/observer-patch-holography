"""Compare signed operations at three readers. No dates enter this check."""

from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RUN = run_path(str(HERE / "acquire.py"))
LAB, TRAIN = RUN["LAB"], RUN["TRAIN"]
B, C, S, R = (RUN[k] for k in "BCSR")
GRAPH = run_path(str(HERE.parents[1] / "loop_test/check.py"))["graph"]
DIGEST = "447ba18750f7547bd2ed6241546778b124658dd8959f5b2233d752bf34938b30"


def forecast(original, level, c, s, r):
    """Move the selected source within its intake and leave all else fixed."""
    _, sites, keep, _, offsets = LAB["panel"](level, 1, False)
    decode = TRAIN["BOOK"]["READ"]["READ"]["decode"]
    priorities = {}
    predicted = original.copy()
    for x, y, j in RUN["changes"](c, s, r):
        h = sites[x]
        order = list(decode(h, offsets[h], True, "030405"))
        if x == S:
            rank = next(v for v in order if LAB["step"](x, v) == R)
            order.remove(rank)
            order.append(rank)
        selected = next(v for v in order if LAB["step"](x, v) == y)
        order.remove(selected)
        order.insert(j, selected)
        priorities[x] = order
        result = []
        for intake, block in groupby(original[x], lambda v: v >= 3):
            values = list(block)
            if intake:
                values.sort(key=order.index)
            result.extend(values)
        predicted[x] = tuple(result)
    return keep, offsets, sites, priorities, predicted


def observed(raw, prior, level, c, s, r):
    keep, offsets, sites, priorities, expected = forecast(prior, level, c, s, r)
    decode = TRAIN["BOOK"]["READ"]["READ"]["decode"]
    books = {}
    for x, word in zip(keep, raw, strict=True):
        h = sites[x]
        codes = bytes(k & 7 for k in bytes.fromhex(word))
        assert max(codes) < 6
        if x in priorities:
            books[x] = tuple(
                priorities[x][k-3] if k >= 3 else (k+offsets[h]) % 3 for k in codes
            )
        else:
            books[x] = tuple(decode(h, offsets[h], True, codes.hex()))
    assert books == expected and len(books) == 85
    return books


def cost(n):
    assert 2 <= n <= 6
    return Fraction((n-1)**2, 2*n)


def compare(books, c, s, r):
    """Check all four links and all distinct-answer blocks, including wrap."""
    _, _, sends, receipts = GRAPH(books)
    delivery = {issue: receipts[key] for key, issue in sends.items()}
    spans = ((S, 1, 2), (C, c, 5), (S, s, 6), (R, r, 9))
    for k in range(8):
        offset = 6*k
        for i, (x, start, end) in enumerate(spans):
            word = books[x][offset+start-1:offset+end]
            assert len(set(word)) == len(word) == end-start+1
            y, nxt, _ = spans[(i+1) % 4]
            turn = 6 if i == 3 else 0
            assert delivery[x, offset+end-1] == (y, offset+nxt-1+turn)
    return sum(cost(end-start+1) for _, start, end in spans)


def verify():
    raw = gzip.decompress(RUN["PATH"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    baseline = {}
    for (level, _, _, _, q), books, marks in TRAIN["records"](True):
        if q == 15:
            assert books[C][0] < 3 and books[S][1] < 3
        if q == 31:
            baseline[level] = books, marks[1][1][2]
    stats = {level: Counter() for level in baseline}
    for record, design in zip(json.loads(raw), RUN["settings"](), strict=True):
        setting, fingerprints, marks, words = record
        level, c, s, r = design
        assert tuple(setting) == design
        assert len(fingerprints) == 2 and all(len(bytes.fromhex(f)) == 32 for f in fingerprints)
        assert level == 202 or fingerprints[0] == fingerprints[1]
        prior, at_b = baseline[level]
        assert marks[1] == at_b
        books = observed(words, prior, *design)
        stats[level][compare(books, c, s, r)] += 1
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for level, counts in verify().items():
        print(level, sum(counts.values()), min(counts), max(counts))
        _, sites, _, dist, _ = LAB["panel"](level, 1, False)
        print("S C R B", *(2*sites[x]+dist[sites[x]] % 2 for x in (S, C, R, B)))
