"""Compare first returns on the parent archives. The later pair is contact order only."""
from itertools import groupby, pairwise
from pathlib import Path
from runpy import run_path

SIDE = run_path(str(Path(__file__).resolve().parents[1] / "side_read.py"))
E = SIDE["E"]
ROSTER = E["ROSTER"]
LEFT = (75, 48, 29, 16)
RIGHT = (75, 54, 33, 16)


def route(words, path, start):
    """First subsequent use of each door, matched by ordinal since a shared cut."""
    contacts = []
    for u, v in pairwise(path):
        a, b = words[str(u)], words[str(v)]
        door = ROSTER[str(u)][0].index(v)
        slot = 3+ROSTER[str(v)][1].index(u)
        send = a.index(door, start)
        if contacts:
            # No intervening issue group on this route.
            gap = a[start:send+1]
            assert gap == bytes(sorted(gap, key=lambda c: c < 3))
            assert sum(c < 3 for c in gap) <= 3
        number = a[:send].count(door)
        take = [i for i, c in enumerate(b) if c == slot][number]
        contacts.append((send, take))
        start = take+1
    return contacts


def blocks(span):
    return sum(incoming for incoming, _ in groupby(span, lambda c: c >= 3))


def bill(span):
    # 75's receipts from 48, 54, 104 and issues to 48, 54, 104, in that order.
    return tuple(span.count(c) for c in (3, 4, 5, 2, 1, 0))


def first(w, events):
    assert len(events) == len(w)
    for c, entry in zip(w, events, strict=True):
        assert (c >= 3) == (entry["kind"] == "credit")
        assert entry["gateway"] == (0, 1, 7, 7, 1, 0)[c]
    start = w.index(2)
    end = next(i for i, x in enumerate(events) if x["kind"] == "credit"
               and x["latestForeignCredit"] >= 247)
    assert events[start]["contact"][1:] == [2, 45]
    assert w[end] == 3 and w[end-1] < 3 and w[end+1] == 4
    span = w[start+1:end+1]
    assert blocks(span) == 3 and span.count(4) == 2
    assert events[end]["clock"]["credit"]-events[start]["clock"]["credit"] == sum(bill(span)[:3])
    return start, end, bill(span)


def echo(row, more, bills, other):
    words = {u: bytes.fromhex(row["words"][u]+x) for u, x in more["extra"].items()}
    at75, at16 = (row["journals"][u]["events"]+more["replies"][u] for u in ("75", "16"))
    start, end, cost = first(words["75"], at75)
    bills.add(cost)
    left = route(words, LEFT, start)
    heard = left[-1][1]
    assert left[0][0] == start and at16[heard]["latestForeignCredit"] == at75[start]["clock"]["credit"]
    # A retained maximum at 75 alone would not identify both paths.
    for path, arrival in ((LEFT, end), (RIGHT, end+1)):
        back = route(words, path[::-1], heard+1)
        assert back[-1][1] == arrival
        assert at16[back[0][0]]["clock"]["credit"] == at75[arrival]["latestForeignCredit"]
    if words["75"][start:start+3] != bytes((2, 0, 1)):
        return 0
    right = route(words, RIGHT, start+1)
    assert right[0][0] == start+2 and right[-1][1] == heard+1
    assert words["16"][heard:heard+2] == bytes((4, 5))
    span = words["75"][start+3:end+2]
    assert blocks(span) == 3 and span.count(4) == 3
    assert tuple(a-b for a, b in zip(bill(span), cost)) == (0, 1, 0, 0, -1, -1)
    other.add(bill(span))
    return 1


def pivots_of_differences(rows):
    base = next(iter(rows))
    differences = {tuple(x-y for x, y in zip(row, base)) for row in rows}
    pivots = []
    for j in range(6):
        pivot = next((a for a in differences if a[j]), None)
        if pivot is not None:
            pivots.append(j)
            differences = {tuple(pivot[j]*x-a[j]*y for x, y in zip(a, pivot))
                           for a in differences}
    return pivots


def later(panel):
    """Follow first subsequent issues. No later foreign mark is assumed or decoded."""
    row = panel["arms"]["0/0/0"]
    words = {u: bytes.fromhex(x) for u, x in row["all"]["words"].items()}
    w, prefix = words["75"], bytes.fromhex(row["words"]["75"])
    cut = w.index(prefix)
    assert w.rindex(prefix) == cut
    assert [panel["opening"][u][1] for u in ("75", "48")] == [132, 171]
    # Both opening totals are complete turns. Check the ordinal anchors in 75's journal.
    events = row["journals"]["75"]["events"]
    assert [x["contact"][1:] for x in events if x["gateway"] == 7] == [[2, 45], [1, 58], [2, 46]]
    for query, response, count54 in ((45, 59, 2), (46, 61, 1)):
        start = cut+[i for i, x in enumerate(prefix) if x == 2][query-45]
        pairs = route(words, LEFT+LEFT[-2::-1], start)
        end = pairs[-1][1]
        assert pairs[0][0] == start and 44+w[cut:start+1].count(2) == query
        assert 57+w[cut:end+1].count(3) == response
        span = w[start+1:end+1]
        assert sum(c >= 3 for c in span) == 5 and blocks(span) == 3
        assert span.count(4) == count54


def check():
    data, returns, side = E["R"]["data"](), E["followup"](), SIDE["read"]()
    assert data.keys() == returns.keys() == side.keys()
    bills, other = set(), set()
    echoes = double = extra = 0
    for name, panels in data.items():
        later(panels["48/1"])
        for key, rows in returns[name].items():
            for arm, more in rows.items():
                double += echo(panels[key]["arms"][arm], more, bills, other)
                echoes += 1
        # Only 16, 75 and 104 have local words in the side archive.
        for rows in side[name].values():
            for row in rows.values():
                w = bytes.fromhex(row["words"]["75"])
                bills.add(first(w, row["events"]["75"])[2])
                extra += 1
    assert (echoes, double, extra) == (144, 64, 48)
    assert len(bills) == 7 and pivots_of_differences(bills) == [0, 2, 3, 4, 5]
    assert pivots_of_differences(bills | other) == list(range(6))
    return {"echoes": echoes, "double": double, "side": extra, "bills": len(bills)}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
