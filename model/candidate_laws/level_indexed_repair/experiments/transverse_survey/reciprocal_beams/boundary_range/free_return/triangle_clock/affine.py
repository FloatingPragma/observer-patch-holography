"""Fit two receipt clocks to bilateral order with independent origins and rates."""

from fractions import Fraction as Q


def hull(points, lower):
    """Vertices of the lower or upper convex hull, ordered by first coordinate."""
    by_x = {}
    for x, y in points:
        if x not in by_x or (y < by_x[x] if lower else y > by_x[x]):
            by_x[x] = y
    vertices = []
    for c in sorted(by_x.items()):
        while len(vertices) >= 2:
            a, b = vertices[-2:]
            cross = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
            if cross > 0 if lower else cross < 0:
                break
            vertices.pop()
        vertices.append(c)
    return vertices


def add_crossings(upper, lower, legs, a, b, grant):
    """Only add order comparisons along an identified single-grant chain."""
    last = {}
    for ticket, issued, got in legs:
        for event in (issued, got):
            if event is None or event[0] not in (a, b):
                continue
            home, _, credit = event
            if home == a and b in last:
                old, t = last[b]
                lower.setdefault((credit, old[2]), (grant, t, old, ticket, event))
            if home == b and a in last:
                old, t = last[a]
                upper.setdefault((old[2], credit), (grant, t, old, ticket, event))
            last[home] = event, ticket


def optimal_width(upper, lower):
    # r = rate_a/(rate_a+rate_b). Eliminating offsets gives an upper
    # envelope of linear lower bounds for a common bin width in credits.
    # A fixed rate pair works when this envelope is below the proposed width.
    lines = {0: (0, None)}
    for a, b in hull(upper, True):
        for u, v in hull(lower, False):
            intercept = v - b
            slope = a - u - intercept
            if slope not in lines or intercept > lines[slope][0]:
                lines[slope] = intercept, ((a, b), (u, v))
    active = []
    for slope, (intercept, edges) in sorted(lines.items()):
        while active:
            previous, base, _, start = active[-1]
            crossing = Q(base - intercept, slope - previous)
            if start is None or crossing > start:
                break
            active.pop()
        active.append((slope, intercept, edges, crossing if active else None))

    def required(r):
        return max(Q(m) * r + b for m, (b, _) in lines.items())

    candidates = [(required(Q(0)), Q(0)), (required(Q(1)), Q(1))]
    candidates.extend(
        (m * r + b, r) for m, b, _, r in active if r is not None and 0 < r < 1
    )
    width, r = min(candidates)
    witnesses = []
    for m, b, edges, start in active:
        if m * r + b == width and edges is not None:
            hi, lo = edges
            witnesses.append(
                dict(slope=m, intercept=b, aBeforeB=upper[hi], bBeforeA=lower[lo])
            )
    assert 0 < r < 1
    # Verify the joint offset against *every* original cross-home bound,
    # including the constraints eliminated by the two convex hulls.
    least_offset = max((1 - r) * v - r * (u + width) for u, v in lower)
    greatest_offset = min((1 - r) * (b + width) - r * a for a, b in upper)
    assert least_offset <= greatest_offset
    assert any(w["slope"] <= 0 for w in witnesses)
    assert any(w["slope"] >= 0 for w in witnesses)
    equal_rate = required(Q(1, 2))
    return dict(
        infimumWidth=str(width),
        rateFraction=str(r),
        equalRateWidth=str(equal_rate),
        normalizedOffset=str(least_offset),
        support=witnesses,
    )
