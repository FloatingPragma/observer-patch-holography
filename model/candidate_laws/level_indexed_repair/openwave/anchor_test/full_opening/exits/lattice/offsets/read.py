"""Hold each completed two-loop reading until its next mark. Exact arithmetic."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).resolve().parents[1] / "clock/read.py"))


def held(slots, raw, payer, pairs):
    issues = 0
    heard = set()
    marks = []
    for op in raw:
        if op >= 251:
            heard.add(slots[32][op - 251])
        else:
            if payer in heard:
                marks.append(issues)
            issues += 1
            heard.clear()
    assert len(marks) == len(pairs) == 12
    squares = [sum(pair) ** 2 for pair in pairs]
    assert squares == squares[:3] * 4
    assert all(b - a == 6 for a, b in zip(marks, marks[3:]))
    # No interpolation beyond the last measured mark.
    return [v for v, (a, b) in zip(squares, pairwise(marks)) for _ in range(b - a)]


def correlations(word):
    # Six origins in the archive. No wrapped observations in the check.
    assert len(word) >= 18 and word[6:] == word[:-6]
    x = [6 * v - sum(word[:6]) for v in word]

    def corr(k):
        return sum(a * b for a, b in zip(x[:6], x[k : k + 6], strict=True))

    a, b, c = map(corr, range(3))
    if not a:
        assert len(set(word)) == 1
        return 0, True, None
    assert c < 0
    # Three times each Fourier weight. Twice each cosine.
    weights = (a - c + (3 * b + a + 2 * c), a - c - (3 * b + a + 2 * c), a + 2 * c)
    assert min(weights) >= 0
    cos = (2, 1, -1, -2, -1, 1)
    for k in range(3, 13):
        assert 6 * corr(k) == sum(v * cos[j * k % 6] for j, v in enumerate(weights, 1))
    turns = [word[k : k + 6] for k in range(6)]
    reversible = word[:6][::-1] in turns
    separated = all(w[0] == w[1] or w[1] == w[2] for w in turns)
    if separated:
        assert a - 2 * b + c == 0 and a > b
    return sum(v > 0 for v in weights), reversible, separated


def observations():
    assert sha256(decompress((C["RHYTHM"] / "arrivals.json.gz").read_bytes())).hexdigest() == (
        "d9f7f659e235ac9439826d438cdf6e37ce44acacdb2eec95c1a8d35df031e5e1"
    )
    counts = Counter()
    for seed, slots, _, setting, label, pages, offset in C["READ"]["samples"]():
        if (seed, setting) != (1744, 2):
            continue
        raw = bytes.fromhex(pages["32"])[offset : offset + 48]
        for payer, pairs in C["cuts"](slots, pages, offset).items():
            word = held(slots, raw, payer, pairs)
            n, reversible, separated = correlations(word)
            counts[n, reversible, separated] += 1
            if payer == 21 and label in ("AB", "BA"):
                assert word[:6] == [4, 1, 1, 1, 1, 1]
            if n:
                # Project onto any one of the values occurring once per three marks.
                vals = [sum(v) ** 2 for v in pairs[:3]]
                unique = next(z for z in vals if vals.count(z) == 1)
                y = [v == unique for v in word]
                assert any(y[i] and not y[i + 1] for i in range(6))
                assert not any(y[i : i + 3] == [True, False, True] for i in range(6))
    assert counts == {
        (0, True, None): 26,
        (2, True, True): 122,
        (2, False, True): 18,
        (3, True, False): 54,
        (3, False, False): 80,
    }
    print("Issue records by (nonzero frequencies, reversible, separated changes)", counts)


def times(p, q):
    a = [0] * (len(p) + len(q) - 1)
    for i, v in enumerate(p):
        for j, w in enumerate(q):
            a[i + j] += v * w
    return a


def minus(p, q):
    return [x - y for x, y in zip(p, q, strict=True)]


def waiting():
    # A = N/D, B = M/E in ascending coefficient order.
    N = [0, 56, 1, 1, 1, -9]
    D = [560, -494, 1, 1, 1, -19]
    M = [0, 0, 0, 0, 0, 1]
    E = [56, -55, 0, 0, 0, 0]
    for p, q, mean in ((N, D, 12), (M, E, 60)):
        assert q[0] > sum(map(abs, q[1:])) and sum(p) == sum(q)
        assert sum(i * a for i, a in enumerate(minus(p, q))) == mean * sum(q)
    a = [F(0)]
    for i in range(1, 6):
        a.append(F(N[i] - sum(D[j] * a[i - j] for j in range(1, i + 1)), D[0]))
        assert a[i] > a[i - 1] / 2
    assert -D[1] - sum(2 ** (j - 1) * D[j] for j in (2, 3, 4)) > D[0] // 2
    assert D[5] < 0
    # (1-A)(1-B)/(1-AB) = (1-z)/(1-9z/10).
    assert times(times(minus(D, N), minus(E, M)), [10, -9]) == times(
        minus(times(D, E), times(N, M)), [10, -10]
    )
    assert F(1, 12) + F(1, 60) == F(1, 10)
    # The positive, reversible two-state comparison. XYX requires a skipped issue.
    pxy, pyx = F(1, 12), F(1, 60)
    x, y = F(1, 6), F(5, 6)
    assert x * pxy == y * pyx and 1 - pxy - pyx == F(9, 10)
    assert x * pxy * pyx == F(1, 4320)
    assert y * x * pxy * pyx == (x * pxy) ** 2
    print("Waiting example: positive durations, equal means per issue, decay 9/10")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    observations()
    waiting()
