"""Follow the signed differences and prove separation by a repeated configuration."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
lift = run_path(str(HERE / "lift.py"))
read = lift["read"]
theory = read["theory"]
add = read["add"]


def move(hands, t, counts):
    result = Counter()
    for x, k in counts.items():
        h, n = theory["background"](x, t % 2, t % 4 >= 2, hands)
        sides = lift["neighbours"](x)
        sign = 1 if k > 0 else -1
        for j in range(abs(k)):
            index = j if k > 0 else -1 - j
            result[sides[(h + n + index) % 3]] += sign
    return lift["reduced"](result)


def last_contact(hands, start, stripe, k):
    """The finite search limit must reach an explicit certificate in every case."""
    x = (start % 2 - stripe, stripe)
    p = {x: k}
    seen = {}
    last = -1
    for i in range(32):
        origin = min(p)
        pattern = tuple(sorted((add(x, origin, -1), n) for x, n in p.items()))
        key = i % 4, origin[1] % 2, pattern
        if key in seen:
            assert seen[key] > last
            return last
        seen[key] = i
        assert sum(p.values()) == k
        if len(p) < abs(k):
            last = i
        p = move(hands, start + i, p)
    raise AssertionError("no repeat")


def classify():
    results = {k: Counter() for k in (2, 3)}
    for doors in product(range(3), repeat=4):
        hands = doors[:2], doors[2:]
        if theory["repeating"](hands):
            for t, b, k in product(range(4), range(2), (2, -2, 3, -3)):
                results[abs(k)][last_contact(hands, t, b, k)] += 1
    return results


def endpoint(words, records, t):
    return {x: w[:sum(map(int, marks[:t]))]
            for (x, w), (_, marks) in zip(words.items(), records, strict=True)}


def predict(panel, stop):
    """Start with only the panel at the end of one full repeat."""
    _, background = lift["calibrate"](panel)
    hands = tuple(tuple(background[i, b][0] for b in (0, 1)) for i in (0, 1))
    assert theory["repeating"](hands)
    for stripe in range(2):
        assert background[0, stripe][1] == 1 + stripe
        assert background[1, stripe][1] == 0
    p = lift["reconstruct"](panel)
    assert p is not None
    old = [{x: v for x, v in p.items() if lift["parity"](x) == i} for i in (0, 1)]
    for t in range(4, stop):
        current = move(hands, t - 1, old[1])
        yield hands, old[0], current
        old = [old[1], current]


def score(words, records, stop):
    """Check all issue lists after the first repeat, including empty lists."""
    cases = Counter()
    forecast = predict(endpoint(words, records, 4), stop)
    for t, (hands, old, current) in enumerate(forecast, 4):
        for (x, word), (_, marks) in zip(words.items(), records, strict=True):
            if lift["parity"](x) != t % 2:
                continue
            h, n = theory["background"](x, t % 2, t % 4 >= 2, hands)
            shift = old.get(x, 0)
            amount = n + current.get(x, 0) - shift
            assert 0 <= amount <= 3
            expected = tuple((h + shift + j) % 3 for j in range(amount))
            first = sum(map(int, marks[:t]))
            assert word[first:first + int(marks[t])] == expected
            cases["predictions"] += 1
            cases["changed"] += expected != tuple((h + j) % 3 for j in range(n))
            if shift == 2:
                assert amount == 1 and n + current.get(x, 0) + 1 == 4
                cases["impossible short count"] += 1
    return cases


def archive(name, digest):
    raw = gzip.decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def audit():
    small = archive("three.json.gz", "90e4af0e04352893ce43a2f62b5ef3933398c8c16221d6872e92589abee8c47b")
    wide = archive("wider.json.gz", "a0a6ebb03cdd5801e330b82740ed8ac9c30c79a31275753385a686c53b38e3dd")
    stats = Counter()
    for (design, _, _, records), (b, _, _, extra) in zip(small, wide, strict=True):
        assert design == b
        level, rot, desc, mode, _ = design
        stop = 8 if level == 5 else 16
        words = read["local_books"](design, records)
        larger = read["local_books"](b, extra, wide=True)
        for t in range(4, stop + 1, 2):
            left = endpoint(words, records, t)
            right = endpoint(larger, extra, t)
            assert all(right[x] == word for x, word in left.items())
            narrow = lift["reconstruct"](left)
            result = lift["reconstruct"](right)
            assert result is not None, (design, t)
            if mode == "A" and t == stop:
                assert narrow is None
                stats["missed edge"] += 1
            else:
                assert result == narrow
                stats["inside"] += 1
            for lane in (0, 1):
                total = sum(v for x, v in result.items() if lift["parity"](x) == lane)
                assert total == (3 if mode == "B" else -3)
            if mode == "B" and t in (4, 8):
                assert result[-2, -1] == 2
                state, base = lift["calibrate"](right)
                assert (state[-2, -1][0] - base[0, 1][0]) % 3 == 2
                position = (-2, -1)
                first = len(left[position])
                after = endpoint(words, records, t + 1)[position][first:]
                assert after == (2,)
                stats["hidden double"] += 1
        stats.update(score(words, records, stop))
    return stats


if __name__ == "__main__":
    print(classify())
    print(audit())
