"""Check all deterministic encodings of the three outside charge reports."""

from collections import Counter
import json
from math import prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
RIM = (0, 256, 512, 768, 1024)
MANIFEST = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"


def instrument():
    release = json.loads((HERE.parent.parent / "readings.json").read_text())
    records = json.loads((HERE.parent / "readings.json").read_text())
    assert release["run"] == records["run"]
    assert release["run"]["manifest_sha256"] == MANIFEST
    assert records["rows"]["ordinary"]["joint"] == [[0.2] * 5] * 5
    moves = {
        (x["start"], frozenset(x["edge"])): x["end"] for x in release["shell"]["moves"]
    }
    words = [(i, (i + delta) % 5) for i in range(5) for delta in (2, 3)]
    outside = []
    for i, (h, lower) in enumerate(words):
        charges = tuple(0 if j == h else -3 if j == lower else 1 for j in range(5))
        z = charges[2:]
        result = tuple((1 - x if x in (0, 1) else x) for x in (h, lower))
        target = words.index(result) if result in words else None
        for shift in range(5):
            start = (i + 2 * shift) % 10
            edge = frozenset((RIM[shift], RIM[(shift + 1) % 5]))
            assert moves[start, edge] == (
                None if target is None else (target + 2 * shift) % 10
            )
        outside.append(
            (z, "quiet" if target == i else "exit" if target is None else "pair")
        )
    return outside


def partitions(n):
    """Restricted growth labels, one representative per set partition."""
    if n == 1:
        yield (0,)
    else:
        for left in partitions(n - 1):
            for k in range(max(left) + 2):
                yield (*left, k)


def criteria(rows, label):
    cells = [(label[z], move) for z, move in rows]
    even, odd = Counter(), Counter()
    for k, m in cells:
        even[k] += 2 if m == "quiet" else 1
        odd[k] += 0 if m == "quiet" else 1
    # Twice the average surprise has log of a product as its variable part.
    a = [even[k] * (even[k] if m == "quiet" else odd[k]) for k, m in cells]
    diagonal = prod(a[::2]) == prod(a[1::2])
    offdiag = all(even[k] == odd[k] for k, m in cells if m == "pair")
    mirror = all(
        (label[x] == label[y]) == (label[x[::-1]] == label[y[::-1]])
        for x in label
        for y in label
    )
    return diagonal, offdiag, mirror


def census():
    rows = instrument()
    letters = sorted({z for z, _ in rows})
    assert len(letters) == 8
    result = Counter()
    for p in partitions(len(letters)):
        result[criteria(rows, dict(zip(letters, p)))] += 1
    return result


if __name__ == "__main__":
    print(instrument())
    print(census())
