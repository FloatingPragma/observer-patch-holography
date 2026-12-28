"""Read the observer books independently of the simulator."""

from collections import Counter, deque
from dataclasses import asdict, dataclass
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Event:
    entry: int
    credit: int
    receipt: bool
    peer: int
    mask: int


class Books:
    def __init__(self, trial, roster):
        self.events = {}
        self.delivers = {}
        issues, receipts = {}, {}
        for name, words in trial["words"].items():
            node = int(name)
            neighbors = roster[name]
            counts = Counter()
            credit = 0
            events = []
            for entry, word in enumerate(bytes.fromhex(words), start=1):
                op = word & 7
                assert op < 6
                receipt = op >= 3
                peer = sorted(neighbors)[op - 3] if receipt else neighbors[op]
                credit += receipt
                event = Event(entry, credit, receipt, peer, word >> 3)
                events.append(event)
                counts[receipt, peer] += 1
                edge = (peer, node) if receipt else (node, peer)
                key = (*edge, counts[receipt, peer])
                (receipts if receipt else issues)[key] = (node, entry)
            self.events[node] = events

        for key in issues.keys() | receipts.keys():
            if key[0] in self.events and key[1] in self.events:
                send, get = issues[key], receipts[key]
                assert self.at(send).mask == self.at(get).mask
                self.delivers[send] = get

    def at(self, position):
        node, entry = position
        return self.events[node][entry - 1]

    def earliest_paid(self, start, target):
        reached = {start}
        todo = deque([start])
        while todo:
            point = todo.popleft()
            node, entry = point
            future = []
            if point in self.delivers:
                future.append(self.delivers[point])
            if entry < len(self.events[node]):
                future.append((node, entry + 1))
            for successor in future:
                if successor not in reached:
                    reached.add(successor)
                    todo.append(successor)
        first = min(entry for node, entry in reached if node == target)
        return self.at((target, first))


def first_report(events, bit):
    return next((ev for ev in events if ev.receipt and ev.mask & bit), None)


def first_difference(left, right):
    return next((a, b) for a, b in zip(left, right) if a != b)


def intake(events, credit):
    return next(ev for ev in events if ev.receipt and ev.credit == credit)


def read_archive(name):
    with gzip.open(HERE / name, "rt") as stream:
        return json.load(stream)


def shortest(rosters, start, end, bound):
    paths = [[start]]
    for _ in range(bound + 1):
        arrived = [p for p in paths if p[-1] == end]
        if arrived:
            return sorted(arrived)
        paths = [p + [n] for p in paths for n in rosters[str(p[-1])] if n not in p]
    return []


def fronts():
    raw = read_archive("books.json.gz")
    cases = {}
    cuts = {}
    for key, trial in raw["trials"].items():
        case = tuple(map(int, key.split("-")))
        cases[case] = Books(trial, raw["rosters"])
        cuts[case] = trial["activation"]

    for (d, fill, echo, mark, reply), books in cases.items():
        if not (mark or reply):
            continue
        blank = cases[d, fill, echo, 0, 0]
        for node, events in books.events.items():
            assert [(e.receipt, e.peer) for e in events] == [
                (e.receipt, e.peer) for e in blank.events[node]
            ]

    results = []
    for depth_text, path in raw["paths"].items():
        depth = int(depth_text)
        a, b = path[0], path[-1]
        assert shortest(raw["rosters"], a, b, depth) == [path]
        for case, books in cases.items():
            d, fill, echo, mark, reply = case
            if d != depth:
                continue
            cut = cuts[case]
            source = books.at((a, cut["aEntry"]))
            assert source.receipt and source.entry == source.credit == 2
            window = books.events[b]
            expected = books.earliest_paid((a, source.entry), b)
            assert first_report(window, 1) == (expected if mark else None)
            if d == 2:
                trigger = books.at((b, cut["bEntry"]))
                assert trigger.receipt and trigger.peer == 2042
                assert trigger.credit == (6 if fill else 5)
                expected = books.earliest_paid((b, trigger.entry), a)
                assert first_report(books.events[a], 2) == (expected if reply else None)
            alternate = d, 1 - fill, echo, mark, reply
            other = cases[alternate].events[b]
            change, opposite = first_difference(window, other)
            assert change.entry <= min(cut["bEntry"], cuts[alternate]["bEntry"])
            assert change.receipt and opposite.receipt
            assert change.credit == opposite.credit and change.peer != opposite.peer
            for e in books.events[b][: change.entry - 1]:
                assert e.mask & 1 == 0
            if not fill and echo == 0 and mark and not reply:
                full = cases[d, 1, 0, 1, 0]
                results.append(
                    dict(
                        depth=d,
                        target=b,
                        entry=change.entry,
                        credit=change.credit,
                        shortagePayer=change.peer,
                        filledPayer=opposite.peer,
                        shortageReport=asdict(first_report(window, 1)),
                        filledReport=asdict(first_report(full.events[b], 1)),
                    )
                )
    a = int(raw["paths"]["2"][0])
    for mark in (0, 1):
        for reply in (0, 1):
            off, on = [cases[2, 0, echo, mark, reply].events[a] for echo in (0, 1)]
            first, second = first_difference(off, on)
            assert (
                first.receipt and second.receipt and first.credit == second.credit == 7
            )
            assert first.entry == second.entry == 12 and first.peer != second.peer
            assert (
                cases[2, 1, 0, mark, reply].events[a]
                == cases[2, 1, 1, mark, reply].events[a]
            )
    echoed = [cases[2, 0, echo, 0, 1].events[a] for echo in (0, 1)]
    return dict(
        fronts=results,
        roundTrip=[
            dict(reading=asdict(intake(e, 7)), reply=asdict(first_report(e, 2)))
            for e in echoed
        ],
    )


def aperture():
    raw = read_archive("aperture-books.json.gz")
    rails = raw["rails"]
    a, b, d = rails[0][0], rails[0][-1], raw["D"]
    assert shortest(raw["rosters"], a, b, 3) == sorted(rails)
    assert shortest(raw["rosters"], a, d, 4) == sorted(p + [d] for p in rails)
    cases = {}
    for key, trial in raw["cases"].items():
        r, filled, tagged, mode = key.split("-")
        rail, fill, tag = map(int, (r, filled, tagged))
        books = Books(trial, raw["rosters"])
        cases[rail, fill, tag, mode] = books
        at_b = intake(books.events[b], 5)
        assert at_b.peer == trial["activation"]["payerAtFive"]
        if not fill:
            assert at_b.peer == rails[1 - rail][-2] and at_b.mask == tag
        choice = dict(
            none=False, always=True, read=at_b.peer == 2021, reverse=at_b.peer != 2021
        )[mode]
        observed = first_report(books.events[d], 2)
        if choice:
            expected = books.earliest_paid((b, trial["activation"]["bEntry"]), d)
            assert expected == observed
        else:
            assert observed is None
        assert (intake(books.events[d], 8).peer == b) == bool(fill)
    blank = cases[0, 0, 0, "none"].events[d]
    for (rail, fill, tag, mode), books in cases.items():
        if not fill:
            assert books.events[d][:14] == blank[:14]
            assert intake(books.events[d], 8) == blank[13] and blank[13].peer == 1932
        else:
            left, right = first_difference(blank, books.events[d])
            assert left.entry == right.entry == 14
            assert right.credit == 8 and right.peer == b
    marked = [cases[r, 0, 1, "none"].events[d] for r in (0, 1)]
    left, right = first_difference(*marked)
    assert left.credit == right.credit == 9 and left.peer == right.peer == 1928
    return dict(
        rails=rails,
        atThroat=[asdict(intake(cases[r, 0, 1, "none"].events[b], 5)) for r in (0, 1)],
        downstreamHead=asdict(blank[13]),
        nextRailRead=[asdict(left), asdict(right)],
        downstreamAnalyzer=asdict(first_report(cases[1, 0, 0, "read"].events[d], 2)),
    )


if __name__ == "__main__":
    out = json.dumps(dict(**fronts(), aperture=aperture()), indent=2) + "\n"
    path = HERE / "readings.json"
    if sys.argv[1:] == ["--write"]:
        path.write_text(out)
    else:
        assert path.read_text() == out
    print(
        "Verified two sets of 32 held histories, all internal ticket pairs and the two switches."
    )
