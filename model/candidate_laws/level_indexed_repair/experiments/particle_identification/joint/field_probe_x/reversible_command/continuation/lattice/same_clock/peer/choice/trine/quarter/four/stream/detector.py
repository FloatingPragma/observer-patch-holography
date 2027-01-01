"""Laboratory decoder and independent checks against the earlier enrollment."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DEVICE = run_path(str(HERE.parent / "device.py"))
AXES = (0, 1, 4, 2, 7, "T")
# T is the earlier, supplied six-way preparation. State its frequencies here.
TARGET = (
    ((1, 0),) * 2
    + ((2, 0),) * 5
    + ((5, 1),) * 4
    + ((6, 1),)
    + ((7, 0),) * 3
    + ((7, 1),)
)


def decode(word, axis, negative=None):
    r, p, q, a, b, coin, side, spare, pole = [word >> k & 1 for k in range(9)]
    if axis == "T":
        assert negative in (0, 1)
        v, z = TARGET[word >> 5]
    else:
        if negative is None:
            negative = pole
        if axis == 0:
            x, y = (1, 1) if coin else (side, 1 - side)
        else:
            x, y = (side if coin else 1), coin
        v = x + 2 * y + 4 * (spare if x != y else 1)
        z = 0 if axis == 0 else x
        if axis:
            for _ in range((1, 4, 2, 7).index(axis)):
                v = DEVICE["Q"]["rotate"](v)
    f = a + 2 * b + 4 * (a ^ b ^ z ^ negative)
    return DEVICE["lift"](v, f, r, p, q)


def check():
    native, _ = run_path(str(HERE.parent / "read.py"))["archive"]()
    for axis in AXES:
        for negative in (0, 1):
            old = Counter(DEVICE["enroll"](axis, negative))
            new = Counter(decode(x, axis, negative) for x in range(512))
            assert new == old if axis == "T" else new == old + old

    # Fixed setting D000 on L+. One trial gives three D orders
    # and the three U receipts. A complete deterministic period of
    # 2^19 cannot give the triple product law for any decoder.
    counts = Counter()
    for w in range(512):
        cfg = decode(w, 1, 0)
        report = cfg[3] + tuple(native[i, cfg[i], 0, 0] for i in range(3))
        counts[report] += 1
    assert Counter(counts.values()) == {4: 32, 12: 32}
    N = 1 << 19
    distances = F()
    for weights in product((1, 3), repeat=3):
        i, j, k = weights
        expected = F(N * i * j * k, 128**3)
        distances += 32**3 * abs(expected - round(expected))
    assert distances / (2 * N) == F(1, 16)
    assert 1 - F(N, 64**4) == F(31, 32)
    print(
        "D000 at L+. Triple discrepancy at least 1/16 for any decoder of this period."
    )

    # Check the second measurement from the paid outlet responses.
    def measure(axis, turned, question):
        sides = DEVICE["context"](question)
        for w in range(512):
            cfg = decode(w, axis, 0)
            yield tuple(native[i, c, turned, sides[i]] for i, c in enumerate(cfg))

    def hits(axis, turned):
        return sum(sum(bits) % 2 == 0 for bits in measure(axis, turned, 4))

    assert list(measure(1, 0, 0)) == list(measure(1, 1, 0))
    assert sum(sum(b) % 2 == 0 for b in measure(1, 1, 0)) == 128
    assert hits(1, 1) == 512 and hits(1, 0) + hits(2, 0) == 640
    print("All twelve fixed preparations match. Z 128/512. M 512/512 against 640/1024.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
