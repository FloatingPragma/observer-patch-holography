"""Verify the extra transports and product mixtures in WORD_PARITY.md."""

from fractions import Fraction as Q
from gzip import decompress
from itertools import product
from json import loads
from pathlib import Path
from runpy import run_path

# Load the same enumeration and table convention as the earlier flag laws.
F = run_path(str(Path(__file__).with_name("flag_laws.py")))
C = F["C"]
B1, B3, B4 = F["LAWS"][0], F["LAWS"][2], (35, 30, 24, 19)


def flag_check():
    data = loads(decompress(Path(__file__).with_name("fourth.json.gz").read_bytes()))
    assert F["coordinates"](B4) == (-2, 2, 20, 152)
    assert all(B4[i] >= B4[i + 1] for i in range(3))
    for (i, j, m), (a, b, *row) in zip(C["cases"](), data, strict=True):
        assert (i, j) == (a, b)
        C["check"]((-2, 2, 20, 152), m, row)
    assert len(data) == 4142
    print("Verified 4,142 B4 transports including all failures.")


def score(p):
    return 8 * p * (3 - 2 * p + 2 * p * p)


def mixture(t):
    p = (1 - t) / 2
    h = score(p) - 9
    b3 = 100 * t * t
    b4 = 9 * t * (1 - 7 * t - t * t)
    b1 = t * (1 - 39 * t + 11 * t * t)
    assert h + b1 + b3 + b4 == 1
    for i in range(4):
        actual = h / 8 + sum(
            weight * Q(q[i], F["denom"](q))
            for weight, q in [(b1, B1), (b3, B3), (b4, B4)]
        )
        assert actual == p**i * (1 - p) ** (3 - i)


def rates():
    # Both sides of each identity above are cubics in t.
    for t in map(Q, range(4)):
        mixture(t)
    assert score(Q(19, 39)) < 9 + Q(3, 4)
    for h, lo in [(Q(3, 4), 4874384688), (Q(7, 8), 4937344941)]:
        assert score(Q(lo, 10**10)) < 9 + h < score(Q(lo + 1, 10**10))
        print(f"h = {h}, {lo / 10**10:.10f} < P < {(lo + 1) / 10**10:.10f}")
    assert (9 + Q(7, 8)) / 8 == Q(79, 64)


def alignment_fraction(k, requests):
    # Each entry gives a word and its reachable indices after a successful flag.
    masks = list(product((-1, 1), repeat=k))
    return Q(
        sum(
            all(
                len({mask[i] * word[i] for i in indices}) <= 1
                for word, indices in requests
            )
            for mask in masks
        ),
        len(masks),
    )


def controls():
    plus = ((1, 1), (0, 1))
    neg = ((-1, -1), (0, 1))
    other = ((1, -1), (0, 1))
    forced = ((1, -1), (1,))
    assert alignment_fraction(2, [plus, neg, forced]) == Q(1, 2)
    assert alignment_fraction(2, [plus, neg, other]) == 0
    assert alignment_fraction(2, [forced]) == 1
    assert alignment_fraction(3, [((1, 1, -1), (0, 1, 2))]) == Q(1, 4)
    print("Sign reversals, forced indices and conflicting words checked.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    controls()
    rates()
    flag_check()
