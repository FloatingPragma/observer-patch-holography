"""Count every attempt. See RETAINED.md for the protocol and confidence proof."""

from fractions import Fraction as Q
from itertools import product
from math import factorial
from pathlib import Path
from runpy import run_path

N = 2**32
COST = 8
# Order Z, H, K, V, R, S, a, a', b, b'. Take a lower or upper confidence limit.
UP = (-1, 1, -1, 1, -1, 1, 1, 1, 1, 1)
ODDS = (50, 50, 307, 2, 101, 89, 1280, 8192, 1280, 1348)
POWER = (71, 71, 434, 2, 142, 126, 1280, 8192, 1280, 1348)
MATCH = (113, 120, 854)
EVENTS = (
    (0, 0, 1, 1),
    (0, 1, 1, 1),
    (1, 1, 1, 1),
    (0, 0, 0, 0),
    (1, 0, 1, 0),
    (1, 1, 1, 0),
)


def indicators(i, j, x, y, star):
    """Settings, actual bits and indicator of a retained star, after matching."""
    if any(v not in (0, 1) for v in (i, j, x, y, star)):
        raise ValueError("Binary inputs required")
    joint = [int(star and row == (i, j, x, y)) for row in EVENTS]
    return joint + [(1 - i) * x, i * x, (1 - j) * y, j * y]


def adjust(i, value, n, *, power=False):
    """Use setting probability 1/4 for joint events, 1/2 for a wing."""
    m = 4 if i < 6 else 2
    sign = UP[i]
    if power:
        t = POWER[i]
        return (value + Q(sign * COST * m * t, n)) / (1 - Q(sign, 2 * (t - 1)))
    t = ODDS[i]
    k = 2 if i < 6 else 1
    return value * (1 + Q(sign, 2 * (t - 1))) + Q(sign * COST * k * m * t, n)


def score(counts, n=N):
    """Positive rejects. Invalid or incomplete batches must never be tested."""
    if type(n) is not int or n < 1 or len(counts) != 10:
        raise ValueError("Need a positive batch size and ten counts")
    if any(type(x) is not int or not 0 <= x <= n for x in counts):
        raise ValueError("Counts must be integers from zero to the batch size")
    return gap([Q(c * (4 if i < 6 else 2), n) for i, c in enumerate(counts)], n)


def gap(normalized, n):
    z, h, k, v, r, s, a, ap, b, bp = [adjust(i, x, n) for i, x in enumerate(normalized)]
    cells = (z - h + r - s - v, r - s - v, k - h - v)
    c, d, e = [
        max(0, x * (1 - Q(1, 2 * t)) - Q(COST * t, n))
        for x, t in zip(cells, MATCH, strict=True)
    ]
    return (c + d) / a + e / ap - max(b, bp)


def check():
    # Series lower bound on exp(8). All 13 one-sided tests fit into 0.5%.
    assert sum(Q(COST**i, factorial(i)) for i in range(25)) > 13 * 200
    # Verify the three implication inequalities pointwise, including erased trials.
    for x, xp, y, yp, star in product(range(2), repeat=5):
        z, h, k, v, r, s = [
            (x, xp)[i] == a and (y, yp)[j] == b and star for i, j, a, b in EVENTS
        ]
        lists = (x, xp, y, yp)
        assert z - h + r - s - v <= (lists == (1, 0, 1, 0))
        assert r - s - v <= (lists == (1, 1, 0, 1))
        assert k - h - v <= (lists == (0, 1, 1, 1))
    model = run_path(str(Path(__file__).with_name("two_limit.py")))
    raw = model["quantum"](Q(1, 3))
    # Two fair choices. A star survives on one of the two fair erasure outcomes.
    probs = [Q(0)] * 10
    for (i, j, x, label, y), prob in raw.items():
        for keep in (0, 1):
            for idx, ans in enumerate(indicators(i, j, x, y, keep and label == 0)):
                probs[idx] += prob * ans / 8
    assert probs[3] == 0
    normalized = [p * (4 if i < 6 else 2) for i, p in enumerate(probs)]
    adverse = [
        adjust(i, v, N, power=True) if v else Q(0) for i, v in enumerate(normalized)
    ]
    assert all(UP[i] * (adverse[i] - v) >= 0 for i, v in enumerate(normalized))
    margin = gap(adverse, N)
    assert Q(1258, 10**7) < margin < Q(1259, 10**7)
    assert score([0] * 10) < 0
    # The test uses a fixed list of counts across the whole trial.
    counts = [round(N * p) for p in probs]
    assert score(counts) > margin
    print("Rational count test and both error bounds verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
