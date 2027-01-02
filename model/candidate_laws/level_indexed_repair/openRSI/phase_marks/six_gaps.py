"""A six-gap action bound at W. Read the archives and verify integer certificates."""

from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import combinations, groupby, product
import json
from math import factorial
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
RELEASE = HERE.parents[1] / "openwave/anchor_test/full_opening/release"
BIDS = (3, 6, 7, 10, 14, 16, 19, 20, 23, 29, 30, 34)
ARCHIVES = {
    "whole": "3115c9e662b5b9c972d7f1b0573d2242a24d8556df18144d919641e4170964ae",
    "early": "b6877a04eac469b2486a167e31e61500243100b203590bc2bfb8e61bdc4824c6",
}


def answer(suffix):
    bits = []
    for incoming, group in groupby(enumerate(suffix), lambda item: item[1] >= 251):
        if incoming:
            entries = list(group)
            assert suffix[entries[-1][0] + 1] < 251  # Closing issue at W.
            bits.extend([int(len(entries) > 1)] * len(entries))
            if len(bits) >= 5:
                return tuple(bits[:5])
    raise AssertionError("Five receipts required")


def records():
    free, changed = {}, {}
    for folder, expected in ARCHIVES.items():
        raw = decompress((RELEASE / folder / "books.json.gz").read_bytes())
        assert sha256(raw).hexdigest() == expected
        words, rows = json.loads(raw)
        for reverse, n, bid, t, amount, mark, _, pages in rows:
            if bid not in BIDS or amount not in (0, 3):
                continue
            key = reverse, n, bid
            w = bytes.fromhex(words[pages[35]])
            if not amount:
                assert t == 0 and key not in free
                free[key] = w
            else:
                assert mark == 2 * t - 1 and (key, t) not in changed
                changed[key, t] = w
    assert set(free) == set(product((False, True), (96, 102), BIDS))
    assert set(changed) == set(product(free, range(25, 43)))
    words = {}
    comparisons = 0
    for key, reference in free.items():
        assert all((op >= 251) == (i % 2 == 0) for i, op in enumerate(reference[:84]))
        ans = {}
        for t in range(25, 43):
            mark = 2 * t - 1
            w = changed[key, t]
            assert w[:mark] == reference[:mark] and w[mark] < 251
            ans[t] = answer(w[mark:])
        assert all(ans[t] == ans[t + 6] for t in range(25, 37))
        bits = "".join(str(ans[t][1]) for t in range(25, 31))
        assert words.setdefault(key[2], bits) == bits
        for i, j in combinations(range(25, 37), 2):
            separates = any(ans[i + d][1] != ans[j + d][1] for d in range(6))
            assert separates == ((j - i) % 6 != 0)
            if j - i <= 5:
                comparisons += 1
    assert comparisons == 48 * 45
    assert {b: words[b] for b in (10, 3, 23, 16)} == {
        10: "011000",
        3: "001000",
        23: "001010",
        16: "111001",
    }
    print("W second bits", words)
    print(
        len(free),
        "free records,",
        len(changed),
        "interventions,",
        comparisons,
        "pairs at distance one through five",
    )


# Grid x=.030i, y=.003j. Values of sin, cos and sinc are rounded down
# after evaluating Taylor polynomials with one common denominator.
SCALE = 10**8
DEN = 1000**220 * factorial(221)
COEFF = tuple((-1) ** (k // 2) * (DEN // (1000**k * factorial(k))) for k in range(221))


def trig(n, normalize):
    """Cosine and either sine or sinc at n/1000."""
    n2 = n * n
    c = COEFF[220]
    s = 0
    for k in range(218, -1, -2):
        c = c * n2 + COEFF[k]
        s = s * n2 + COEFF[k + 1]
    return c * SCALE // DEN, s * (1000 if normalize else n) * SCALE // DEN


# Slopes in tenths. Coefficients of the three linear forms in hundredths.
ROWS = (
    (0, 2, 317, 272, 48, 79, -9, 46),
    (2, 3, 299, 278, 17, 71, 7, 42),
    (3, 5, 260, 281, -23, 64, 6, 36),
)
PI_LOW, PI_HIGH = Q(314, 100), Q(3142, 1000)


def grid():
    # Each sine or cosine error before flooring is bounded by the
    # degree-219 or 220 Taylor remainder. Integrate cosine for sinc.
    for k in (219, 220, 221):
        assert 51**k * SCALE < factorial(k)
    xx = [trig(30 * i, False) for i in range(1701)]
    yy = [trig(3 * j, True) for j in range(5 * 667 + 1)]
    unit = 10000 * SCALE**2
    for left, right, a, b, d, e, f, g in ROWS:
        assert a * a + b * b <= 420**2 and d * d + e * e <= Q(185, 2) ** 2
        assert f * f + g * g <= 50**2 and 102 * (a * d + b * e) >= a * a + b * b
        least = 100 * unit
        for i, (c, s) in enumerate(xx):
            if i <= 667:
                start, end = left * i, right * i
            elif left == 0:
                start, end = 0, 533
            else:
                break
            base = 300 * i * SCALE**2 + 100 * (2 * f * s * c + g * (c * c - s * s))
            u = 100 * (a * s + b * c)
            v = -3 * i * (d * s + e * c)
            least = min(
                least, base + min(u * p + v * q for p, q in yy[start : end + 1])
            )
        assert least > (Q(316544, 100000) if right <= 3 else Q(316, 100)) * unit
        print("Slopes in tenths", left, right, "minimum", least, "over", unit)


def bounds():
    a, d, f = Q(42, 10), Q(37, 40), Q(1, 2)
    # Unchecked tails, then the Hessian estimates.
    target = Q(3156, 1000)
    assert 51 * (1 - d) - f > target
    assert 20 * (1 - 2 * d / PI_LOW) - a - f > target
    assert 533 * Q(3, 1000) > PI_HIGH / 2 and 667 * Q(3, 100) > 20
    assert a + 53 * d + 4 * f < 56
    assert a + 52 * d / 2 < 29
    assert a + 51 * d / 3 < 21

    def error(dy):
        dx = Q(30, 1000)
        return (56 * dx**2 + 2 * 29 * dx * dy + 21 * dy**2) / 8

    assert error(Q(12, 1000)) == Q(9288, 10**6)
    assert error(Q(18, 1000)) < Q(12, 1000)
    # Each rounded product costs <5/SCALE. The two double-angle
    # expressions are sums or doubles of these products.
    assert (
        max(
            abs(a) + abs(b) + 51 * (abs(d) + abs(e)) + 2 * (abs(f) + abs(g))
            for _, _, a, b, d, e, f, g in ROWS
        )
        < 10000
    )
    assert Q(100 * 5, SCALE) < Q(1, 100000)
    assert Q(316, 100) - Q(12, 1000) - Q(1, 100000) > PI_HIGH
    assert Q(316544, 100000) - Q(9288, 10**6) - Q(1, 100000) > target

    # Multiplicity of the shortest gap, then the six equally spaced case.
    gap = Q(28, 1000)
    assert 3 * Q(16, 3) > 5 * PI_HIGH + gap
    assert Q(16, 3) > (5 - 2 - Q(4, 3)) * PI_HIGH + gap
    assert 2 * Q(3, 4) * PI_LOW / (1 - Q(3, 10)) > 2 * target
    assert 2 * target == 2 * PI_HIGH + gap
    assert 6 * Q(5, 6) == 5
    assert sum(Q(2 * j, 6) for j in range(6)) == 5
    print("Sharp six-gap price in units of pi hbar", 5)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    records()
    run_path(str(HERE / "quarters.py"))["check"]()
    grid()
    bounds()
