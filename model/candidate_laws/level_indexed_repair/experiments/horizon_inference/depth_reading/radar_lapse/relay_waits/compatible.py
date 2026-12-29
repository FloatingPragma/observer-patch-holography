"""An event dating witness with positive leg times and stable directed transit.

All numbers below are a possible assignment in centicredits of caller 0.
It uses the measured local door counts and dates. Time in this assignment
is a chart of local clocks for testing compatibility.
"""

from fractions import Fraction as Q


def date(books):
    stamps = {}
    for home, rows in books.items():
        degree = len({e[4] for e in rows if e[2]})
        assert degree in (1, 2, 3)
        tick = 300 // degree
        offset = -150 if home % 2 else 0
        sent = 0
        previous = None
        for version, credit, incoming, _, _, _, _ in rows:
            floor = tick * credit + offset
            if incoming:
                turns = (credit - 1) // degree
                release = 30 if home % 2 else 180
                time = max(floor + 1, 300 * turns + release)
            else:
                time = floor + 8 + 4 * (sent % 3)
                sent += 1
            assert floor <= time < floor + tick
            assert previous is None or time > previous
            stamps[home, version] = time
            previous = time
    return stamps


def check(books, routes):
    times = date(books)
    issues = {}
    for home, rows in books.items():
        for version, _, incoming, _, peer, ordinal, _ in rows:
            if not incoming:
                issues[home, peer, ordinal] = times[home, version]
    directed = {}
    paired = 0
    for home, rows in books.items():
        for version, _, incoming, _, peer, ordinal, _ in rows:
            if incoming and peer in books:
                travel = times[home, version] - issues[peer, home, ordinal]
                assert travel > 0
                assert directed.setdefault((peer, home), travel) == travel
                paired += 1
    first, answer = routes[2], routes[8]
    caller = first[0][0]
    second = routes[4][0]
    spacing = times[caller, second[3]] - times[caller, first[0][3]]
    assert spacing == 100 * (second[4] - first[0][4]) == 9600
    # Test the equal-wavefront-spacing premise in this positive assignment,
    # including the relays used only on the first answer's return route.
    visited = {v for route in (first, answer) for hop in route for v in hop[:2]}
    for home in visited - {caller}:
        arrivals = [
            next(
                times[home, version]
                for version, _, incoming, _, _, _, mask in books[home]
                if incoming and mask & bit
            )
            for bit in (2, 4)
        ]
        assert arrivals[1] - arrivals[0] == spacing
    elapsed = times[answer[-1][1], answer[-1][6]] - times[first[0][0], first[0][3]]
    target = times[answer[0][0], answer[0][3]] - times[first[-1][1], first[-1][6]]
    dwell = sum(
        times[hop[0], hop[3]] - times[prior[1], prior[6]]
        for route in (first, answer)
        for prior, hop in zip(route, route[1:])
    )
    travel = sum(directed[tuple(hop[:2])] for route in (first, answer) for hop in route)
    assert travel + target + dwell == elapsed
    return dict(
        checkedLocalEntries=len(times),
        checkedTransfers=paired,
        directedLinks=len(directed),
        checkedQuestionSpacings=len(visited) - 1,
        commonQuestionSpacingInCallerCredits=str(Q(spacing, 100)),
        minimumTravelInCallerCredits=str(Q(min(directed.values()), 100)),
        callerElapsed=str(Q(elapsed, 100)),
        targetWait=str(Q(target, 100)),
        intermediateWait=str(Q(dwell, 100)),
        transferTime=str(Q(travel, 100)),
    )
