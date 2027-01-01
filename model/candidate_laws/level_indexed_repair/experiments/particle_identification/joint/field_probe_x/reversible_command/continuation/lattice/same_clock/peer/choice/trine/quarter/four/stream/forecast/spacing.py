"""How long can receipt spacing alone preserve the positive L product odds?"""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "check.py"))
READER = BASE["READER"]
N = READER["N"]
H = READER["H"][0]
R = 1 << 17
SHORT = (0, 1, 608, 609)
WIDE = (0, 303, 608, 911)


def overlap(d, period):
    return max(0, period // 4 - min(d % period, -d % period))


def spacings():
    assert H % 2 == 1
    good = set()
    for gap in range(0, R, 2):
        d = H * gap
        low = overlap(d, 256) * 512
        high = overlap(d, R)
        criterion = d % 256 in (32, 224) and high == 0
        assert (low + high == R // 8) == criterion
        if criterion:
            good.add(gap)
    assert len(good) == 512 and min(good) == 608
    assert all(n % 256 in (96, 160) for n in good)
    for a, b in combinations(good, 2):
        assert (a - b) % R not in good
    return good


def joint(signs, offsets):
    # Use actual later receipts, with no cyclic indexing.
    assert len(signs) >= N + max(offsets)
    columns = [signs[i : i + N] for i in offsets]
    return Counter(zip(*columns, strict=True))


def compare(hist):
    assert hist.total() == N
    for width in (1, 2, 3):
        for indices in combinations(range(4), width):
            counts = Counter()
            for answer, n in hist.items():
                counts[tuple(answer[i] for i in indices)] += n
            for pattern in product((0, 1), repeat=width):
                assert counts[pattern] == N * 3 ** pattern.count(0) // 4**width
    for word in product((0, 1), repeat=4):
        assert hist[word] == N * (3 ** word.count(0) - (-1) ** sum(word)) // 256
    for prefix in product((0, 1), repeat=3):
        a, b = (hist[prefix + (bit,)] for bit in (0, 1))
        assert (
            Fraction(b, a + b)
            == (Fraction(7, 27), Fraction(2, 9), Fraction(1, 3), 0)[sum(prefix)]
        )


def parity(hist):
    """Read all four signs, including starts with no positive."""
    even = sum(n for word, n in hist.items() if sum(word) % 2 == 0)
    fresh = sum(
        N * 3 ** word.count(0) // 256
        for word in product((0, 1), repeat=4)
        if sum(word) % 2 == 0
    )
    assert (even, fresh) == (262144, 278528)
    # Supplied flip probabilities. Integrate the channel exactly, with no draw.
    rates = (Fraction(1, 8),) * 4
    scaled = Counter()
    words = tuple(product((0, 1), repeat=4))
    for original, n in hist.items():
        for observed in words:
            mass = Fraction(n)
            for a, b, q in zip(original, observed, rates, strict=True):
                mass *= 1 - q if a == b else q
            scaled[observed] += mass
    assert scaled.total() == N
    assert sum(n for w, n in scaled.items() if sum(w) % 2 == 0) == even
    assert all(
        sum(n for w, n in scaled.items() if w[i]) == N * 5 // 16 for i in range(4)
    )
    assert scaled[1, 1, 1, 1] == N * Fraction(5, 16) ** 4 - 648
    assert N * (1 + Fraction(3, 8) ** 4) / 2 == even + 5184
    print("Even counts", even, fresh, "with supplied flips", even, even + 5184)
    return even, fresh


def main():
    good = spacings()
    native, _ = run_path(str(HERE.parent.parent / "read.py"))["archive"]()
    fixed = BASE["table"](native, 1, 0)
    positive = bytes(int(u.bit_count() % 2 == 0) for u, _, _ in fixed)
    assert positive == bytes(32 <= w % 128 < 64 for w in range(512))
    raw = decompress((HERE.parent / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == READER["DIGEST"]
    books = json.loads(raw)
    assert [(r["level"], r["reverse_priority"]) for r in books] == [
        (n, p) for n in (2, 202) for p in (False, True)
    ]
    saved = []
    for row in books:
        phases = READER["marks"](row, extra=max(WIDE))
        assert len(phases) == N + max(WIDE)
        signs = bytes(positive[(s >> (10 if s & 1 else 1)) & 511] for s in phases)
        results = []
        for offsets in (SHORT, WIDE):
            hist = joint(signs, offsets)
            compare(hist)
            results.append(hist)
        assert results[0] == results[1]
        # Compare the two preceding gaps with the shortest good even gap.
        assert joint(signs, (0, 607))[1, 1] == N // 16
        early = joint(signs, (0, 606))[1, 1]
        d = 606 * H
        assert early == N // 2 // R * (512 * overlap(d, 256) + overlap(d, R)) != N // 16
        saved.append((results[0], early))
    assert all(r == saved[0] for r in saved)
    print(
        "Even gaps",
        len(good),
        "first",
        min(good),
        "short span",
        max(SHORT),
        "606 control",
        saved[0][1],
    )
    print(
        "Three positives then minus, plus",
        saved[0][0][1, 1, 1, 0],
        saved[0][0][1, 1, 1, 1],
    )
    parity(saved[0][0])
    return saved[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
