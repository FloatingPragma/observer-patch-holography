"""Forecast one chosen first receipt from earlier public receipts."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

SOURCE = Path(__file__).resolve().parent.parent
READER = run_path(str(SOURCE / "read.py"))
DECODER = run_path(str(SOURCE / "detector.py"))
N = 1 << 19
HALF = N // 2
AXES = (0, 1, 2, 4, 7)
LAGS = (HALF, 1 << 17, 1 << 13)


def split(u, v):
    """Remove D's common reversal from the other three differences."""
    d = u ^ v
    return (d & 7) ^ (7 * (d >> 3))


def predict(v, u, last):
    """Four straight V, four U and D's turned V. Low bit is A."""
    a, b, c = [(split(u, v) >> j) & 1 for j in range(3)]
    turn = (a ^ b ^ c) | (c << 1) | (a << 2)
    return u, v, u ^ turn ^ (15 * ((u >> 3) ^ last))


def products(reply):
    u, v, _ = reply
    return tuple(
        (u ^ ((u ^ v) & (s | ((s.bit_count() % 2) << 3)))).bit_count() % 2 for s in AXES
    )


def table(native, axis, pole):
    def measure(word):
        cfg = DECODER["decode"](word, axis, pole)
        return tuple(
            sum(native[i, c, int(k == 2), int(k != 0)] << i for i, c in enumerate(cfg))
            for k in range(3)
        )

    return [measure(w) for w in range(512)]


def variation(a, b):
    assert a.total() == b.total()
    return Fraction((a - b).total(), a.total())


def dictionary(native):
    labels = {}
    balanced = []
    for axis in AXES:
        pool = Counter()
        for pole in (0, 1):
            replies = table(native, axis, pole)
            assert replies[:256] == replies[256:]
            assert len(set(replies)) == 160
            assert len(set((u, v) for u, v, _ in replies)) == 80
            assert all(products(r)[AXES.index(axis)] == pole for r in replies)
            by_v, by_u, by_d, by_pair = {}, {}, {}, {}
            for w, (u, v, turned) in enumerate(replies):
                assert by_v.setdefault(w & 255, v) == v
                assert by_u.setdefault(w & 127, u) == u
                assert by_d.setdefault(w & 7, turned >> 3) == turned >> 3
                # Alternative experiment. Pool just two products at the first two lags.
                pair = ((v & 3) | (u & 12)).bit_count() % 2
                assert by_pair.setdefault(w & 127, pair) == pair
                assert (u.bit_count() % 2 == pair) == (split(u, v) == 7)
                key = v, u, turned >> 3
                expected = predict(*key)
                assert expected == (u, v, turned)
                if axis in (0, 1):
                    assert labels.setdefault(key, expected) == expected
                else:
                    assert labels[key] == expected
                pool[expected] += 1
        balanced.append(pool)
    assert len(labels) == len(set(labels.values())) == 320
    assert len(set(map(products, labels.values()))) == 10
    counts = [Counter() for _ in range(2)]
    coarse = [Counter() for _ in range(2)]
    for i, pool in enumerate(balanced[:2]):
        for reply, n in pool.items():
            counts[i][split(*reply[:2])] += n
            coarse[i][products(reply)] += n
    assert counts == [
        {1: 128, 2: 128, 5: 128, 6: 128, 7: 512},
        {1: 256, 2: 128, 5: 256, 6: 128, 7: 256},
    ]
    assert variation(*balanced[:2]) == variation(*coarse) == Fraction(1, 4)
    print("320 outlet forecasts, 10 product vectors. Balanced Z/L distance 1/4.")


def replay(row, fixed, changing):
    stream = READER["marks"](row)
    words = READER["sample"](stream)
    # Verify the three inputs to predict for every target in the second half.
    # The dictionary checks the response at each of these residues for all poles.
    assert Counter(w & 255 for w in words[HALF:N]) == dict.fromkeys(range(256), 1024)
    for lag, mask in zip(LAGS, (255, 127, 7), strict=True):
        data = bytes(w & mask for w in words[:N])
        assert data[HALF:] == data[HALF - lag : N - lag]
    changes = sum(
        changing[words[t]][1] != changing[words[t - HALF]][1] for t in range(HALF, N)
    )
    assert changes == HALF // 2
    if row["level"] == 202:
        v = fixed[words[0]][1]
        u = fixed[words[HALF - LAGS[1]]][0]
        last = fixed[words[HALF - LAGS[2]]][2] >> 3
        assert (v, u, last) == (13, 8, 1)
        assert predict(v, u, last) == fixed[words[HALF]] == (8, 13, 14)

    # Short comparison includes the actual continuation after the first period.
    positive = bytes(int(u.bit_count() % 2 == 0) for u, _, _ in fixed)
    assert {w for w, b in enumerate(positive) if b} == {
        w for w in range(512) if 32 <= w % 128 < 64
    }
    signs = bytes(positive[w] for w in words)
    hits = [sum(a & b for a, b in zip(signs[:N], signs[j:])) for j in (0, 1, 2)]
    assert hits == [131072, 32768, 0]
    print(
        HALF,
        "targets per fixed pole. V changes with varying pole",
        changes,
        "L+ double positives at 0, 1, 2",
        hits,
    )


def main():
    native, _ = run_path(str(SOURCE.parent / "read.py"))["archive"]()
    dictionary(native)
    fixed = table(native, 1, 0)
    changing = table(native, 1, None)
    raw = decompress((SOURCE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == READER["DIGEST"]
    rows = json.loads(raw)
    assert [(r["level"], r["reverse_priority"]) for r in rows] == [
        (level, p) for level in (2, 202) for p in (False, True)
    ]
    jump = READER["H"][0]
    assert jump % 128 == 59 and (jump // 512) % 128 == 56
    for row in rows:
        replay(row, fixed, changing)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
