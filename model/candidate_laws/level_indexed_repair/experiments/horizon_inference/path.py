"""Registered locations and finite checks on the actual receiving component."""

from collections import deque


def program(near, hands, sink):
    distance = {0: 0}
    queue = deque([0])
    while queue:
        u = queue.popleft()
        for v in near[u]:
            if v != sink and v not in distance:
                distance[v] = distance[u] + 1
                queue.append(v)
    diameter_from_home = max(distance.values())
    target = min(h for h, d in distance.items() if d == diameter_from_home)
    period = 3 * len(distance)
    hand = hands.copy()
    source = 0
    visited = set()
    steps = []
    home_credit = 0
    cut = None
    while True:
        visited.add(source)
        side = hand[source]
        hand[source] = (side + 1) % 3
        receiver = near[source][side]
        steps.append((source, side, receiver))
        if receiver == sink:
            if cut is not None and len(steps) > cut + 3 * period:
                break
            continue
        source = receiver
        if source == 0:
            home_credit += 1
            if cut is None and len(visited) == len(distance):
                cut = len(steps)
                launch = home_credit
    tour = steps[cut : cut + period]
    assert len({(h, side) for h, side, _ in tour}) == period
    assert steps[cut : cut + 3 * period] == tour * 3
    return steps, dict(
        target=target,
        distance=diameter_from_home,
        component=len(distance),
        cut=cut,
        launch=launch,
        period=period,
        homeDegree=sum(v != sink for v in near[0]),
        targetDegree=sum(v != sink for v in near[target]),
    )
