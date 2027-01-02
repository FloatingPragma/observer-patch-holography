"""Recover the three-reader signs and test exact frequency alternatives."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import groupby, product
from json import loads
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILE = HERE.parents[1] / "independent_time" / "books.json.gz"
DIGEST = "b3784a219ec5d289242a8d5f5db5165a320ba6ec05efb08562033a257c8adc1a"
# Each row gives the receiver, then its three payers in incoming slot order.
# Each payer has its own outgoing door to this receiver, numbered from zero.
READERS = (
    (65266, ((65277, 2), (65271, 0), (65173, 0))),
    (65180, ((65183, 1), (65171, 0), (65157, 2))),
    (64128, ((65153, 2), (64135, 2), (62721, 0))),
)


def contacts(raw, u, payers):
    def page(v):
        return bytes.fromhex(raw[str(v)])

    word = page(u)
    assert all(x % 8 < 6 for x in word)
    for slot, (payer, door) in enumerate(payers, 3):
        issues = [x // 8 for x in page(payer) if x % 8 == door]
        assert issues == [x // 8 for x in word if x % 8 == slot]
    marks = []
    for incoming, group in groupby(word, lambda x: x % 8 >= 3):
        if incoming:
            slots = tuple(x % 8 for x in group)
            # Slot 3 is the companion. Primary 5 and secondary 4 alternate.
            clock = 5 - len(marks) % 2
            assert slots in ((clock,), (3, clock))
            marks.append(1 if 3 in slots else -1)
        elif len(marks) == 12:
            return tuple(marks)
    raise AssertionError("missing closing issue")


def records():
    raw = decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = loads(raw)
    for direction in (0, 1):
        rows = data[f"202/{direction}"]
        flips = {}
        for choices in product("fo", repeat=3):
            key = "".join(choices)
            _, pages, _ = rows[key]
            signs = [contacts(pages, *r) for r in READERS]
            for mode, series in zip(key, signs, strict=True):
                start = 1 if mode == "o" else -1
                assert series == tuple(start * (-1) ** (i // 2) for i in range(12))
            left, middle, right = (s[0] for s in signs)
            flips[key] = (int(left != middle), int(right != middle))
        assert flips["fff"] == (0, 0) and flips["ofo"] == (1, 1)
        (x, y), (z, w) = flips["off"], flips["ffo"]
        assert (x * w - y * z) % 2 == 1
        print("Scan", direction, "left and right parities", (x, y), (z, w))


def witness(q):
    """Synchronized primary samples with rest and alternating pure waves."""
    assert q > 0 and q.numerator % 8 == 0
    A, B = q.numerator // 8, q.denominator
    a, b = 2 * A * B - 1, 2 * A * B + 1
    assert all(i > 0 and i % 2 for i in (a, b, B))
    assert b * b == a * a + q * B * B
    return a, b, B


def candidates(cap, low, high):
    """Necessary superset for fixed clock offsets. The odd lift is unbounded."""
    assert 0 < low <= high
    for a in range(1, cap, 2):
        for b in range(a + 2, cap + 1, 2):
            numerator = a * a * (b * b - a * a)
            odd = 1
            while low * odd * odd <= numerator:
                q = F(numerator, odd * odd)
                assert q.numerator % 8 == 0
                if q <= high:
                    yield a, b, odd, q
                odd += 2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    records()
    assert witness(F(8)) == (1, 3, 1)
    low, high = F(97, 100), F(103, 100)
    assert not list(candidates(5, low, high))
    assert (1, 7, 7, F(48, 49)) in candidates(7, low, high)
    assert 7**2 == 1 + F(48, 49) * 7**2
    print("Illustrative band [0.97, 1.03] excluded through harmonic 5.")
    print("Harmonic 7 admits q = 48/49 with synchronized clocks.")
