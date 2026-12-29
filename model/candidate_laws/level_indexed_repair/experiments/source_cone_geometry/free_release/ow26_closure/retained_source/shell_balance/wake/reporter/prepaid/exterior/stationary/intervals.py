"""Check local receipt intervals and a common-rate calendar for stations 16 and 20."""

from collections import defaultdict
from fractions import Fraction
from graphlib import TopologicalSorter
import gzip
import json
from pathlib import Path
from runpy import run_path

EXTERIOR = Path(__file__).resolve().parents[1]
ordered_tickets = run_path(str(EXTERIOR / "read.py"))["ordered_tickets"]


def archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def receipts(local):
    return {
        home: [event for event in events if event[1] == home]
        for home, events in local.items()
    }


def check_enclosures(local, source):
    # Keep the two ends distinct. Sending two tickets successively does not
    # establish which arrived first if their receiving ends are different.
    prior = defaultdict(set)
    for home, events in local.items():
        previous = None
        for ticket in events:
            end = (home, ticket)
            if previous is not None:
                prior[end].add(previous)
            if ticket[1] == home:
                prior[end].add((ticket[0], ticket))
            prior[end]
            previous = end
    ancestors = {}
    for end in TopologicalSorter(prior).static_order():
        ancestors[end] = set().union(*(ancestors[p] | {p} for p in prior[end]))
    received = receipts(local)

    def event(home, index):
        return home, received[home][index - 1]

    clocks = [(30, 1), (source, 1), (source, 2), (30, 2), (30, 4), (source, 3)]
    if any(len(received.get(home, [])) < i for home, i in clocks):
        return False
    endpoints = [event(home, i) for home, i in clocks]
    return all(left in ancestors[right] for left, right in zip(endpoints, endpoints[1:]))


def shared_calendar(local, predecessors, positions, prefix):
    # Between integer dates allow 128 steps, each long enough for any one
    # direct transfer. Use fixed dates only for arrivals at 16 and 20.
    subdivisions = 128
    assert len(predecessors) < subdivisions and len(positions) < 64
    anchors = {}
    counts = receipts(local)
    for home, offset in ((16, Fraction(3, 2)), (20, 0)):
        for index, ticket in enumerate(counts.get(home, []), start=1):
            anchors[ticket] = subdivisions * (offset + index)
    order = list(TopologicalSorter(predecessors).static_order())
    last_prefix = -subdivisions
    arrivals = {}
    for earlier_batch in (True, False):
        for ticket in order:
            if (ticket in prefix) != earlier_batch:
                continue
            floor = max(
                (arrivals[p] for p in predecessors[ticket]),
                default=-subdivisions,
            )
            if not earlier_batch:
                floor = max(floor, last_prefix)
            date = anchors.get(ticket, floor + 1)
            assert date > floor, (ticket, date, floor)
            arrivals[ticket] = date
        if earlier_batch and prefix:
            last_prefix = max(arrivals.values())

    endpoints = {}
    for ticket, arrival in arrivals.items():
        src, dst, _ = ticket
        flight = Fraction(abs(positions[src] - positions[dst]), 64)
        assert 0 < flight < 1
        endpoints[ticket] = (arrival - flight, arrival)
    for home, events in local.items():
        timestamps = [endpoints[t][0 if t[0] == home else 1] for t in events]
        assert all(i < j for i, j in zip(timestamps, timestamps[1:]))
    if prefix and len(prefix) < len(endpoints):
        assert max(endpoints[t][1] for t in prefix) < min(
            endpoints[t][0] for t in endpoints if t not in prefix
        )
    for event, date in anchors.items():
        assert endpoints[event][1] == date
    return len(counts.get(16, [])), len(counts.get(20, []))


def main():
    data = archive(EXTERIOR / "books.json.gz")
    original = archive(EXTERIOR.parent / "books.json.gz")
    roster = data["roster"]
    positions = {home: i for i, home in enumerate(sorted(map(int, roster)))}
    _, source, _ = data["homes"]
    for label, donor in zip(("B", "C"), data["donors"], strict=True):
        row = data["rows"][str(donor)]
        prep = original["rows"][str(donor)]["budgets"]
        for n in range(4):
            prefix = prep[str(n)]["shots"]["plain"]["words"]
            _, _, prefix_tickets = ordered_tickets(prefix, roster)
            for mode in ("plain", "tagged"):
                science = row["trials"][str(n)][mode]["words"]
                words = {
                    h: prefix.get(h, "") + science.get(h, "")
                    for h in set(prefix) | set(science)
                }
                local, prior, marks = ordered_tickets(words, roster)
                assert all(marks[t] == m for t, m in prefix_tickets.items())
                observed = check_enclosures(local, source)
                assert observed == (label == "B" and n == 3)
                counts = shared_calendar(local, prior, positions, prefix_tickets)
                assert counts == (2, 3 if observed else 1)
            print(f"{label}{n}   receipts at 16,20 {counts}   B/30 enclosure {observed}")
        local, prior, _ = ordered_tickets(row["joint"], roster)
        observed = check_enclosures(local, source)
        counts = shared_calendar(local, prior, positions, {})
        assert observed == (label == "B")
        assert counts == (2, 3 if observed else 1)
        print(f"{label} joint   receipts at 16,20 {counts}   B/30 enclosure {observed}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
