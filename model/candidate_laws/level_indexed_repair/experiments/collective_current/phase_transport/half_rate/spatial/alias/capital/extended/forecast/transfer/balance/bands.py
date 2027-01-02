"""Exact response arcs. See clock.py for the ten-mark panels and third.py for the detour."""

from fractions import Fraction as F


def fits(times, bits, x):
    by = {}
    for t, b in zip(times, bits, strict=True):
        if by.setdefault(t * x % 1, b) != b:
            return False
    circle = [by[t] for t in sorted(by)]
    return sum(a != b for a, b in zip(circle, circle[1:] + circle[:1])) == 2


def band(times, bits, low, high, closed=False):
    # A phase ordering can change only when two observed points coincide.
    # Include all denominators up to the span, even across missed marks.
    breaks = sorted(
        {
            F(k, d)
            for d in range(1, max(times) - min(times) + 1)
            for k in range(1 + d // 2)
        }
    )
    assert low in breaks and high in breaks
    for x in breaks + [(a + b) / 2 for a, b in zip(breaks, breaks[1:])]:
        assert fits(times, bits, x) == (low < x < high or closed and x == high)
    print(bits, low, high, "upper included" if closed else "open")


def check():
    for m, a, b, c in [(5, 0, F(1, 3), F(1, 3)), (10, F(2, 9), F(2, 7), F(4, 9))]:
        band(range(m), ("0110" * 3)[:m], a, b)
        band(range(m), ("1010" * 3)[:m], c, F(1, 2), True)
    for bits in ("0110", "1010"):
        assert fits(range(4), bits, F(2, 5))
    for n, low in [(11, F(6, 13)), (15, F(8, 17))]:
        times = [*range(1, n + 1), n + 2, n + 4]
        band(times, "10" * (n // 2) + "111", low, F(1, 2), True)
    assert c - b == F(10, 63)
    assert 1 - 2 * c == F(1, 9) < F(1, 4)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
