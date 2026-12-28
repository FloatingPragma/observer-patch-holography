"""Find incompatible clock rates using only matched encounters of one identified body."""

from collections import defaultdict
from fractions import Fraction


def constraints(track):
    visits = defaultdict(list)
    for i, e in enumerate(track):
        visits[e["station"]].append(i)
    by_pair = defaultdict(list)
    for a, positions in visits.items():
        for i, left in enumerate(positions):
            inside = defaultdict(list)
            last = left
            for right in positions[i + 1 :]:
                for middle in range(last + 1, right):
                    b = track[middle]["station"]
                    if b != a:
                        inside[b].append(middle)
                last = right
                for b, found in inside.items():
                    if len(found) >= 2:
                        # For fixed outside endpoints, extreme inner visits give
                        # the strongest valid lower bound with the same enclosing span.
                        c, d = found[0], found[-1]
                        ratio = Fraction(
                            track[d]["credit"] - track[c]["credit"],
                            track[right]["credit"] - track[left]["credit"],
                        )
                        by_pair[a, b].append((left, c, d, right, ratio))
    return by_pair


def equality_slack(track, edges, returns):
    """A third measured timelike segment can give strict slack in an equality cycle."""
    by_stop = [(left - 1, right - 1, who, ticks) for left, right, who, ticks in returns]
    best = None
    count = 0
    products = set()
    for (a, b), forward in edges.items():
        if a >= b or (b, a) not in edges:
            continue
        for x in forward:
            for y in edges[b, a]:
                value = x[-1] * y[-1]
                products.add(value)
                if value != 1:
                    continue
                for outside, reverse, aa, bb in ((x, y, a, b), (y, x, b, a)):
                    start, inner_start, inner_end, end, _ = outside
                    extra = [
                        w
                        for w in by_stop
                        if (start <= w[0] and w[1] <= inner_start)
                        or (inner_end <= w[0] and w[1] <= end)
                    ]
                    if not extra:
                        continue
                    count += 1
                    for left, right, other, ticks in extra:
                        n = len({aa, bb, other})
                        span = max(x[3], y[3]) - min(x[0], y[0])
                        tie = (
                            n,
                            span,
                            max(x[3] - x[0], y[3] - y[0]),
                            right - left,
                            min(x[0], y[0]),
                            aa,
                            bb,
                            other,
                        )
                        candidate = (tie, outside, reverse, left, right)
                        if best is None or candidate < best:
                            best = candidate
    result = dict(
        disallowedWithExtra=count,
        maxDirectTwoProduct=str(max(products, default=0)),
        selected=None,
    )
    if best:
        tie, x, y, first_extra, last_extra = best
        _, span, _, _, _, a, b, c = tie
        result["selected"] = dict(
            stations=[a, b, c],
            span=span,
            enclosures=[
                dict(
                    outside=out,
                    inside=inside,
                    ratio=str(w[-1]),
                    events=[track[k] for k in w[:-1]],
                )
                for out, inside, w in ((a, b, x), (b, a, y))
            ],
            extra=[track[first_extra], track[last_extra]],
        )
    return result


def indirect_cycle(edges, track):
    """Check all directed triangles with each edge set to its best observed ratio."""
    weights = {k: max(w[-1] for w in tests) for k, tests in edges.items()}
    forward = defaultdict(set)
    backward = defaultdict(set)
    for a, b in weights:
        forward[a].add(b)
        backward[b].add(a)
    highest = Fraction()
    witness = None
    # Costs here are powers of 2. Handle general positive rational weights directly.
    for (a, b), v in weights.items():
        if a >= b:
            continue
        for c in forward[b].intersection(backward[a]):
            if a < c:
                score = v * weights[b, c] * weights[c, a]
                if score > highest:
                    highest, witness = score, (a, b, c)
    assert witness and highest > 1
    cycle = [*witness, witness[0]]
    rows = []
    for a, b in zip(cycle, cycle[1:]):
        z = min(
            (w for w in edges[a, b] if w[-1] == weights[a, b]),
            key=lambda w: (w[3] - w[0], w[0]),
        )
        rows.append(
            dict(
                outside=a, inside=b, ratio=str(z[-1]), events=[track[k] for k in z[:-1]]
            )
        )
    return dict(
        maxTriangleProduct=str(highest), stations=list(witness), enclosures=rows
    )
