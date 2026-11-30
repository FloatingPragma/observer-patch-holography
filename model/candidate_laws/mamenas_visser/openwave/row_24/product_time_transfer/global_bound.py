"""Certified bounds over a continuous two-clock calibration using integer cells."""

from fractions import Fraction

import numpy as np

from .coverage import compatible, maximum, strips

DEPTH = 12
HEIGHT = 2**18


def count_events(lows, highs):
    """Sorted starts and ends of the union for each distinct date."""
    order = lows.argsort(axis=1, kind="stable")
    lo = np.take_along_axis(lows, order, axis=1)
    hi = np.take_along_axis(highs, order, axis=1)
    valid = lo <= hi
    hi = np.where(valid, hi, -1)
    ends = np.maximum.accumulate(hi, axis=1)
    before = np.pad(ends[:, :-1], ((0, 0), (1, 0)), constant_values=-1)
    # Count only the newly covered tail of each sorted interval for its date.
    starts = np.maximum(lo, before+1)
    keep = valid & (starts <= hi)
    return np.sort(np.concatenate((2*starts[keep], 2*hi[keep]+1)))


def profile(lows, highs):
    """Maximum number of distinct dates covering an integer ordinate."""
    events = count_events(lows, highs)
    if not events.size:
        return 0, 0
    depth = np.cumsum(1-2*(events % 2))
    peak = int(depth.argmax())
    return int(depth[peak]), int(events[peak]//2)


def cover(panels, depth=DEPTH):
    menus = [strips(p) for p in panels]
    # Work on a grid twice as fine as the leaves to include their midpoints.
    if not menus or not 0 <= depth <= 12:
        raise ValueError("Invalid cover domain")
    den = 2**(depth+1)
    largest = max(max(line) for menu in menus for band in menu for line in band)
    if (HEIGHT+2)*largest*den >= 2**63-1:
        raise OverflowError("Cell endpoint arithmetic exceeds signed int64")
    lines = np.array(menus, dtype=np.int64)
    def section(t):
        return ((den-t)*lines[..., 0] + t*lines[..., 1])*HEIGHT

    divisors = den*lines[..., 2]
    best, witness, leaves = 0, None, []

    def visit(first, last, start, end):
        nonlocal best, witness
        # Rounded projection of affine bounds over the entire closed cell.
        low = np.minimum(start[..., 0], end[..., 0]) // divisors[..., 0]
        high = -(-np.maximum(start[..., 1], end[..., 1]) // divisors[..., 1])
        upper, _ = profile(low, high)
        if upper > best:
            mid = (first+last)//2
            center = section(mid)
            low = -(-center[..., 0] // divisors[..., 0])
            high = center[..., 1] // divisors[..., 1]
            attained, ordinate = profile(low, high)
            if attained > best:
                u, s = Fraction(mid, den), Fraction(ordinate, HEIGHT)
                witness = (u/s, (1-u)/s)
                best = attained
            if upper > best and last-first > 2:
                visit(first, mid, start, center)
                visit(mid, last, center, end)
                return
        leaves.append((first, last, upper))

    visit(0, den, section(0), section(den))
    # Zero-width or sub-grid bands can contain no integer test ordinate.
    if witness is None:
        (p, _), (q, _), (r, _) = panels[0]
        witness = (Fraction(p, 2*q), Fraction(p, 2*r))
    eligible = [i+1 for i, rates in enumerate(panels) if compatible(rates, *witness)]
    bound = max(leaf[2] for leaf in leaves)
    if (len(eligible) < best or bound < len(eligible) or
            leaves[0][0] != 0 or leaves[-1][1] != den or
            any(x[1] != y[0] for x, y in zip(leaves, leaves[1:]))):
        raise ArithmeticError("Cover or independently checked calibration disagrees")
    # Every possible improvement has an integer height inside some projection.
    # Between consecutive starts the active set can only shrink. For each
    # competitive set, the exact unrestricted solver is a safe upper bound.
    threshold = len(eligible)
    subsets = set()
    for first, last, upper in leaves:
        if upper <= threshold:
            continue
        start, end = section(first), section(last)
        low = np.minimum(start[..., 0], end[..., 0]) // divisors[..., 0]
        high = -(-np.maximum(start[..., 1], end[..., 1]) // divisors[..., 1])
        events = count_events(low, high)
        depths = np.cumsum(1-2*(events % 2))
        for value in np.unique(events[(events % 2 == 0) & (depths > threshold)]//2):
            covered = np.any((low <= value) & (value <= high), axis=1)
            subsets.add(tuple(np.flatnonzero(covered).tolist()))
    exact_checks = []
    refined = threshold
    for indices in sorted(subsets, key=lambda s: (-len(s), s)):
        if len(indices) <= len(eligible):
            refined = max(refined, len(indices))
            continue
        count, point = maximum([panels[i] for i in indices])
        refined = max(refined, count)
        if count > len(eligible):
            witness = point
            eligible = [i+1 for i, rates in enumerate(panels) if compatible(rates, *point)]
        exact_checks.append({"dates": [i+1 for i in indices], "max": count})
    if len(eligible) > refined:
        raise ArithmeticError("Witness exceeds refined cover")
    return {"attained": len(eligible), "upper": refined, "cell_upper": bound,
            "exact_subsets": exact_checks,
            "witness": [str(k) for k in witness], "eligible": eligible,
            "leaves": len(leaves), "depth_limit": depth}
