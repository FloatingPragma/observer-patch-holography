"""Check the duration covers for a free observer. All comparisons are integral."""

from bisect import bisect_left, bisect_right
from math import isqrt


def duration(windows):
    """Return inner length, outer length, and width needed to cover every crossing."""
    left, first_end = windows[0]
    last_start, right = windows[-1]
    starts, ends = zip(*windows)
    assert list(starts) == sorted(starts) and list(ends) == sorted(ends)
    assert all(a < b for a, b in windows)
    assert first_end < last_start
    inner_end = ends[bisect_left(starts, first_end)]
    # For each whole unit segment of the crossing range, save the least
    # bracket width that covers the *closed segment*. Round only inwards.
    cover = [None] * (right - left)
    tilt = False

    def add(x, y, width):
        for j in range(max(left, x) - left, min(right, y) - left):
            if cover[j] is None or cover[j] > width:
                cover[j] = width

    for a, b in windows:
        before = bisect_right(ends, a) - 1
        after = bisect_left(starts, b)
        if before >= 0 and starts[before] > first_end:
            add(b, a + isqrt((a - left) * (starts[before] - first_end)), b - a)
        if after == len(windows) or ends[after] >= last_start:
            continue
        tail = last_start - ends[after]
        add(b - isqrt((right - b) * tail), a, b - a)
        if tilt or before < 0 or starts[before] <= inner_end:
            continue
        # Certify |p| <= 1/15. See the two-window cone estimate.
        span = starts[before] - inner_end
        den = a - first_end
        spare = 2 * den - 15 * (first_end - left)
        if spare > 0:
            tilt = (15 * den * (b - a))**2 * (right - b) <= (spare * span)**2 * tail

    assert tilt, "no transverse slope certificate"
    assert None not in cover, "uncovered crossing"
    width = max(cover)
    assert right - left + width < 225  # tilt adds less than one half period
    return last_start - first_end, right - left, width


# Minimum inner length, maximum outer length and maximum width over the releases.
EXPECTED = {
    8: (195, 199, 1),
    21: (192, 199, 2),
    3: (190, 198, 2),
    38: (190, 199, 4),
    10: (186, 199, 4),
    23: (190, 199, 4),
    40: (182, 199, 6),
}
