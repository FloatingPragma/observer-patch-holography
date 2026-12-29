"""Sharp interval bounds from successive receipts with both peer marks available."""

from bisect import bisect_left
from fractions import Fraction as Q


def bounded_gaps(front, peer, origin, other):
    # Put peer receipt k at k in its own units. A remote receipt is bracketed
    # strictly after the mark it heard and before the mark confirming its book.
    boxes = []
    for j, lower in enumerate(front, 1):
        upper = bisect_left(peer, j) + 1
        if lower > 0 and upper <= len(peer):
            boxes.append((j + origin, lower + other, upper + other))
    assert all(lower < u for _, lower, u in boxes)
    assert boxes[-1][0] - boxes[0][0] == len(boxes) - 1

    # Smallest possible upper gap and largest possible lower gap in the
    # closure of the strict inequalities, when the respective bound acts alone.
    largest_lower = None
    smallest_upper = None
    for i, (b, lower, upper) in enumerate(boxes):
        for c, lo, hi in boxes[i + 1 :]:
            low = (Q(hi - lower, c - b), b, c)
            high = (Q(lo - upper, c - b), b, c)
            largest_lower = min(largest_lower or low, low)
            smallest_upper = max(smallest_upper or high, high)
    ceiling, floor = largest_lower[0], smallest_upper[0]
    assert floor > ceiling > 0

    # Give a positive-duration realization near the derived infimum. For every
    # epsilon-small relaxation of the step bounds the finite box slacks are
    # positive. Each lower box propagates forward at the lower step and backward
    # at the upper step. The maximum obeys both slope bounds.
    lo_rate = ceiling * Q(999, 1000)
    hi_rate = floor * Q(1001, 1000)
    dates = [
        max(lower + (j - k) * (lo_rate if j >= k else hi_rate) for k, lower, _ in boxes)
        for j, _, _ in boxes
    ]
    pad = min(u - v for (_, _, u), v in zip(boxes, dates, strict=True)) / 2
    assert pad > 0
    dates = [v + pad for v in dates]
    assert all(lower < v < u for (_, lower, u), v in zip(boxes, dates, strict=True))
    assert all(lo_rate <= y - x <= hi_rate for x, y in zip(dates, dates[1:]))
    return dict(
        first=boxes[0][0],
        last=boxes[-1][0],
        lowerStepCeiling=[str(ceiling), *largest_lower[1:]],
        upperStepFloor=[str(floor), *smallest_upper[1:]],
        ratioInfimum=str(floor / ceiling),
    )
