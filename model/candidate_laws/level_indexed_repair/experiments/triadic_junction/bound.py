"""Exhaust the ordinary two-grant openings cheaper than the witnessed eight."""

from collections import deque
from itertools import combinations, combinations_with_replacement


def _distances(chart, start):
    distance = {start: 0}
    queue = deque([start])
    while queue:
        site = queue.popleft()
        for other in chart[site]:
            if other is not None and other not in distance:
                distance[other] = distance[site] + 1
                queue.append(other)
    return distance


def minimum(chart, source, left, right):
    """Minimum through settlement, capped at the independently witnessed eight.

    The only private difference is the source mask. Follow the bit-present
    opening. Its twin has identical payments and no copy of the bit.
    """
    for site, doors in enumerate(chart):
        assert len(doors) == 3
        for other in doors:
            if other is not None:
                assert (site ^ other) & 1 and site in chart[other]
    distances = {v: _distances(chart, v) for v in (source, left, right)}
    for a, b in combinations((source, left, right), 2):
        assert distances[a][b] == 4

    # Bit-carrying issues connect the three terminals. In a spanning
    # tree their three pair paths use each connecting edge twice.
    # Thus at least 12/2 issues carry the bit and at most one can lack it.
    targets = {left, right}
    best = 8

    def visit(lane, mobile, holes, known, hands, paid, blanks, clean):
        nonlocal best
        if not mobile:
            if targets <= known:
                # Accept even late learning. Check separately that every
                # improving witness has a single informed intake per reader,
                # independent of simultaneous receipt order.
                assert clean
                best = min(best, paid)
            return
        if paid + 1 >= best:
            return
        # Each missing receipt must be reached by some current mobile
        # unit. Ignore hand constraints and allow even a blank unit.
        for reader in targets - known:
            if min(distances[reader][v] for v in mobile) + paid >= best:
                return

        # Each mobile unit is one unit above the retained resident. There
        # are at most two, so the three-issue cap never binds. Delivering
        # immediately is exact here because only the opposite lane receives.
        pending = list(mobile)
        for i, site in enumerate(pending):
            if site % 2 == lane:
                break
        else:
            lane ^= 1
            i, site = 0, pending[0]
        pending.pop(i)
        informed = site in known
        blanks += int(not informed)
        if blanks > 1:
            return

        # Branch on the initial hand only on the site's first issue.
        doors = (hands[site],) if site in hands else range(3)
        for door in doors:
            other = chart[site][door]
            next_hands = {**hands, site: (door + 1) % 3}
            moving = pending.copy()
            if other is not None and other not in holes:
                moving.append(other)
            copied = known | {other} if informed and other is not None else known
            good = other not in targets or (other in holes and informed)
            visit(
                lane,
                moving,
                holes - {other},
                copied,
                next_hands,
                paid + 1,
                blanks,
                clean and good,
            )

    # A grant to an empty reader fills its vacancy before it can pay.
    for grants in combinations_with_replacement(range(len(chart)), 2):
        holes = targets.copy()
        mobile = []
        for site in grants:
            if site in holes:
                holes.remove(site)
            else:
                mobile.append(site)
        visit(0, mobile, holes, {source}, {}, 0, 0, holes == targets)
    return best
