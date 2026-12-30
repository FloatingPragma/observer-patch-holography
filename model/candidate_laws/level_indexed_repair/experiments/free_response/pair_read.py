"""Check every local payment in the pair, serial, single and split experiments."""

from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from read import load, normalize


def inspect(case):
    ring, exits = case["ring"], case["exits"]
    n = len(ring)
    assert n in (5, 6) and len(set(ring + exits)) == 2 * n
    ports = {int(k): sides for k, sides in case["ports"].items()}
    assert set(ports) == {2 * h + i for h in ring + exits for i in (0, 1)}
    inv = {u: u for u in ports}
    controls = case["controls"]
    start = 2 * ring[0]

    def read(b, change=None):
        books, edges = normalize(b, inv, ports)
        assert not any(edges.values()) and not any(p for _, p in books.values())
        for u, (events, _) in books.items():
            if u // 2 in ring:
                j = ring.index(u // 2)
                next_lane = 1 - u % 2
                fwd = 2 * ring[(j + 1) % n] + next_lane
                door = ports[u][0].index(fwd)
                assert ports[u][0][(door + 1) % 3] == 2 * exits[j] + next_lane
                issued = [v for a, v in events if a == u]
                assert issued == [ports[u][0][(door + int(change == u) + k) % 3]
                                  for k in range(len(issued))]
            else:
                assert len(events) == 1 and events[0][1] == u
        return books, set(edges)

    def follow(b, launch, change=None):
        books, edges = read(b, change)
        paths, paid = [], set()
        for lane in launch:
            route = [start + lane]
            receipt = None
            while route[-1] // 2 in ring:
                u = route[-1]
                events = books[u][0]
                k = 0 if receipt is None else events.index(receipt) + 1
                t = events[k]
                assert t[0] == u and t not in paid
                paid.add(t)
                route.append(t[1])
                receipt = t
            paths.append(route)
        assert paid == edges
        return paths

    solo = []
    for side in (0, 1):
        path, = follow(controls[str(side)], [side])
        assert path[:-1] == [2 * h + (i + side) % 2
                             for i, h in enumerate(ring * (1 + n % 2) + ring[:1])]
        assert path[-1] == 2 * exits[0] + 1 - side
        solo.append(len(path) - 1)

    joint = controls["01"]
    for side, path in enumerate(follow(joint, [0, 1])):
        assert path[:-1] == [2 * h + (i + side) % 2 for i, h in enumerate(ring + ring[:1])]
        assert path[-1] == 2 * exits[0] + (side + n + 1) % 2
    together, tickets = read(joint)
    assert sum(solo) - len(tickets) == (10 if n == 5 else 0)
    for first in (0, 1):
        second = start + 1 - first
        serial = controls[f"{first}/{1-first}"]
        separate, after = read(serial)
        assert after == tickets and set(separate) == set(together)
        diff = {v for v in separate if serial[str(v)] != joint[str(v)]}
        assert diff == ({second} if n == 5 else set())
        if n == 5:
            assert separate[second][0][0][1] == together[second][0][0][0] == second

    assert len(case["turns"]) == 2 * n
    split = 0
    for j, b in enumerate(case["turns"]):
        pos = j // 2
        paths = follow(b, [0, 1], 2 * ring[pos] + j % 2)
        ends = sorted(exits.index(p[-1] // 2) for p in paths)
        assert ends == [0, 4 if pos == 0 and n == 5 else pos]
        split += int(ends[0] != ends[1])
    return n, split


def report():
    excluded = {"202": {4}, "2": {4, 21, 28}, "3": {15}, "4": {17, 21}}
    data = load("pairs")
    assert set(data) == set(excluded)
    for level, trials in data.items():
        assert set(map(int, trials)) == set(range(42)) - excluded[level]
        totals = Counter()
        for site, case in trials.items():
            n, split = inspect(case)
            assert n == (5 if int(site) < 12 else 6)
            totals[n] += 1
            totals["turns"] += 2 * n
            totals["splits"] += split
        print(level, totals[5], totals[6], totals["turns"], totals["splits"])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    report()
