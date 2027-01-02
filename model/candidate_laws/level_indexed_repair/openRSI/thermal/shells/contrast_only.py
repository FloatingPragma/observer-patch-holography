"""Exact visibility-only cycle test. See CONTRAST_ONLY.md."""

from fractions import Fraction as F
from itertools import product
from math import ceil, floor

# a0, b0, bH, aH, aS, cS, cT, aT in that order.
CYCLE = (-2, 2, -2, 2, 1, -1, 1, -1)
TARGET = (-1, 1, 0, 0, 1, -1, 1, 0)
Q = 256  # Phase units per turn. Only the test examples use this choice.


def dot(coefficients, row):
    return sum(a * b for a, b in zip(coefficients, row, strict=True))


def extreme(blocks, budget, largest):
    remaining = budget
    result = F(0)
    for price, capacity in sorted(blocks, reverse=largest):
        value = min(remaining, capacity)
        result += price * value
        remaining -= value
    assert remaining == 0
    return result


def predictions(intervals, period=Q):
    """Exact unwrapped target phase intervals for all admissible branches.

    Each input is a closed principal phase interval in [0,period/2].
    Use outward bounds if converting uncertain measured contrasts.
    """
    assert len(intervals) == 8
    assert all(0 <= lft <= rgt <= F(period, 2) for lft, rgt in intervals)
    # Overall reversal preserves every cosine. Keep the first phase positive.
    for tail in product((1, -1), repeat=7):
        left = initial = F(0)
        blocks = []
        signs = (1, *tail)
        for (lo, hi), a, b, s in zip(intervals, CYCLE, TARGET, signs, strict=True):
            lower, upper = sorted((a * s * lo, a * s * hi))
            price = F(b, a)
            left += lower
            initial += price * lower
            blocks.append((price, upper - lower))
        right = left + sum(c for _, c in blocks)
        for k in range(ceil(left / period), floor(right / period) + 1):
            budget = k * period - left
            low = initial + extreme(blocks, budget, False)
            high = initial + extreme(blocks, budget, True)
            yield signs, k, low, high


def folded(point):
    return min(point % Q, -point % Q)


def check_identity():
    # Formal phases in arbitrary units. Absorb the c slope and offset into f.
    # Coordinates are alpha, beta, f0, fH, fS, fT, k, s*k.
    rows = [
        (1, 0, 1, 0, 0, 0, 0, 0),
        (0, 1, 1, 0, 0, 0, 0, 0),
        (0, 1, 0, 1, 0, 0, 0, F(1, 2)),
        (1, 0, 0, 1, 0, 0, F(1, 2), 0),
        (1, 0, 0, 0, 1, 0, 0, 1),
        (0, 0, 0, 0, 1, 0, 0, 0),
        (0, 0, 0, 0, 0, 1, 0, 0),
        (1, 0, 0, 0, 0, 1, 1, 0),
    ]
    assert all(dot(CYCLE, col) == 0 for col in zip(*rows, strict=True))
    assert tuple(dot(TARGET, col) for col in zip(*rows, strict=True)) == (
        0,
        1,
        0,
        0,
        0,
        1,
        0,
        1,
    )


def construct(phases, s):
    """Positive differential slope with no independently imposed upper bound."""
    assert 0 < s < 1 and s != F(1, 2)
    a0, b0, bh, ah, az, cz, ct, at = phases
    d = a0 - b0 + bh - ah
    k = 2 * (Q - d % Q) / (1 - s)
    alpha = az - cz - s * k
    beta = alpha + b0 - a0
    f0, fh = a0 - alpha, ah - alpha - k / 2
    model = (
        f0 + alpha,
        f0 + beta,
        fh + beta + s * k / 2,
        fh + alpha + k / 2,
        cz + alpha + s * k,
        cz,
        ct,
        ct + alpha + k,
    )
    assert all((x - y) % Q == 0 for x, y in zip(model, phases, strict=True))
    assert (ct + beta + s * k - dot(TARGET, phases)) % Q == 0


def interval(row, width=0):
    return [(v - width, v + width) for v in row]


def main():
    check_identity()
    good = (69, 84, 44, 61, 37, 88, 74, 87)
    ambiguous = (64, 84, 44, 61, 37, 88, 74, 97)
    shifted = (69, 84, 46, 61, 37, 88, 74, 87)
    for row, angles, margin in [
        (good, [38], 0),
        (ambiguous, [43, 85], 0),
        (shifted, [], 4),
    ]:
        targets = []
        for signs, _, low, high in predictions(interval(row)):
            phases = tuple(x * y for x, y in zip(signs, row, strict=True))
            assert high == low == dot(TARGET, phases)
            construct(phases, F(24, 49))
            targets.append(folded(low))
        assert sorted(targets) == angles
        gaps = sorted(
            folded(dot(CYCLE, [a * b for a, b in zip(row, (1, *sign), strict=True)]))
            for sign in product((1, -1), repeat=7)
        )
        assert gaps[0] == margin
        if row == good:
            assert gaps[1] == 12
        print("Admissible principal target phases in 1/256 turn:", angles)
    paths = list(predictions(interval(good, F(1, 2))))
    assert len(paths) == 1 and paths[0][2:] == (36, 40)
    assert not list(predictions(interval(shifted, F(1, 4))))
    print(
        "Half-unit errors leave precisely [36,40]. Shift rejected at quarter-unit errors."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
