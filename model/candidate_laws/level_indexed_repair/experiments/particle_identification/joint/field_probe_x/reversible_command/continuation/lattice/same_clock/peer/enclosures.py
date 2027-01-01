"""Conditional on p=8,t=2, how many duration distinctions must reach W?"""

from fractions import Fraction

N, W = 33358336, 32670721
# Pairs of N returns bracketing the potential swaps, then a reference.
SPANS = (
    (1353, 1812),
    (4727, 4909),
    (8217, 8353),
    (11251, 11321),
    (14065, 14569),
    (17061, 17415),
    (19122, 19193),
    (19483, 19637),
    (19637, 19791),
    (19791, 20211),
    (20211, 20229),
    (20313, 20474),
    (20547, 20631),
    (23814, 23898),
    (24667, 24766),
    (25466, 25661),
)
REFERENCE = (25661, 32069)


def returns(ledger):
    """Identify a W receipt inside each direct N issue and immediate W reply."""
    gap = 0
    last_n = last_w = None
    found = {}
    for u, v, _, _, d, c in ledger:
        if u == N:
            gap += 1
            last_n = (d, c) if v == W else None
        if v == N:
            if u == W and last_n is not None and last_n == last_w and gap:
                found[c] = (last_n[1], 8 - gap)
            gap = 0
        if W in (u, v):
            last_w = (d, c) if u == N else None
    return found


def bounds(pair, brackets, changed):
    left, right = pair
    period = 8 * (right - left) - 6 * int(changed)
    scale = 8 * (REFERENCE[1] - REFERENCE[0])
    return (
        Fraction(period - brackets[right][1], scale + 1),
        Fraction(period + brackets[left][1], scale - 1),
    )


def check(ordinary, all_changed, windows):
    ref = returns(ordinary)
    other = returns(all_changed)
    anchors = {n for span in (*SPANS, REFERENCE) for n in span}
    assert all(ref[c] == other[c] for c in anchors)
    assert all(ref[c][1] == (3 if c in (19637, 20211) else 1) for c in anchors)
    events = [14 * k - 3 for k in windows]
    assert max(events) < REFERENCE[0]
    gaps = []
    for pair, tick in zip(SPANS, events, strict=True):
        i, j = pair
        assert [c for c in events if i < c < j] == [tick]
        assert ref[i][0] < ref[j][0]
        gap = bounds(pair, ref, False)[0] - bounds(pair, ref, True)[1]
        assert gap > 0
        gaps.append(gap)
    return min(gaps)
