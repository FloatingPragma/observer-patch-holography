"""Calibrate and steer the occupied ring from paid single-release prices."""

from collections import deque
from pathlib import Path
from runpy import run_path

F = run_path(str(Path(__file__).resolve().parents[1] / "forecast.py"))
HANDS = F["HANDS"]
STABLE = F["STABLE_SET"]
SCAN = tuple(j for j in range(6) for _ in range(3))
PORTS = F["singles"]()


def scan(hand, sources):
    exits = []
    for s in sources:
        hand, catcher = PORTS[hand, s]
        exits.append(catcher)
    return tuple(exits), hand


def decode_scan():
    book = {}
    for h in STABLE:
        word, after = scan(h, SCAN[:13])
        assert word not in book
        book[word] = after
        assert scan(h, SCAN)[1] == h
    assert len(book) == 320 and len({x[:12] for x in book}) < 320
    return book


def corrections(target):
    previous = {
        (after, s): before
        for (before, s), (after, _) in PORTS.items()
        if before in STABLE
    }
    assert len(previous) == 6 * 320
    routes = {target: ()}
    queue = deque([target])
    while queue:
        after = queue.popleft()
        for s in range(6):
            before = previous[after, s]
            if before not in routes:
                routes[before] = (s, *routes[after])
                queue.append(before)
    assert len(routes) == 320 and max(map(len, routes.values())) == 6
    assert all(scan(h, steps)[1] == target for h, steps in routes.items())
    return routes


def audit():
    lookup = decode_scan()
    for target in STABLE:
        corrections(target)
    print(
        f"{len(lookup)} different 13-reading calibrations. Any target reached within six singles."
    )
    print("Histories distinct through twelve:", len({w[:12] for w in lookup}))


if __name__ == "__main__":
    audit()
