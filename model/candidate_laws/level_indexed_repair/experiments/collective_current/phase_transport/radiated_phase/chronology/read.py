"""Date a remote record using paths of paid tickets and one clock at a time."""

from collections import defaultdict
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CLOCKS = {64157: 64132, 62751: 62748, 62737: 63112}


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def build(panel):
    """Edges are a next local word or a matched directed issue and receipt."""
    before, after = defaultdict(list), defaultdict(list)
    paid, delivered = defaultdict(list), defaultdict(list)
    ticks, closings = {}, {}
    for u, row in panel.items():
        book = bytes.fromhex(row["book"])
        motor = CLOCKS.get(u)
        ticks[u], closings[u] = [], []
        intake = []
        for i, token in enumerate(book):
            label, op = divmod(token, 8)
            assert op < 6
            if i:
                before[u, i].append((u, i - 1))
                after[u, i - 1].append((u, i))
            if op < 3:
                v = row["issues"][op]
                paid[u, v].append((i, label))
                if motor in intake:
                    assert intake.count(motor) == 1
                    closings[u].append((i, len(set(intake)) - 2))
                intake.clear()
            else:
                v = row["payers"][op - 3]
                delivered[v, u].append((i, label))
                intake.append(v)
                if v == motor:
                    ticks[u].append((u, i))
    count = 0
    for u, v in set(paid) | set(delivered):
        if u not in panel or v not in panel:
            continue
        for (i, x), (j, y) in zip(paid[u, v], delivered[u, v], strict=True):
            assert x == y
            after[u, i].append((v, j))
            before[v, j].append((u, i))
            count += 1
    return before, after, ticks, closings, count


def reachable(graph, start):
    found = {start}
    stack = [start]
    while stack:
        for step in graph[stack.pop()]:
            if step not in found:
                found.add(step)
                stack.append(step)
    return found


def observation(u, tick, closings):
    i, value = closings[u][tick - 1]
    return (u, i), value


def interval(past, future, ordered):
    earlier = [i for i, vertex in enumerate(ordered, 1) if vertex in past]
    later = [i for i, vertex in enumerate(ordered, 1) if vertex in future]
    return (earlier[-1], later[0])


def run():
    archived = load(HERE.parent / "wider.json.gz")
    middle = 62751
    for key, rows in load(HERE / "books.json.gz").items():
        date, arm = key.split("/")
        delay = int(date)
        panel = {int(u): row for u, row in rows.items()}
        original = archived[f"202/44/0/{delay}"][arm]
        for u in CLOCKS:
            assert original["books"][str(u)].startswith(panel[u]["book"])
        before, after, ticks, closings, matched = build(panel)
        middle_words = [(middle, k) for k in range(len(bytes.fromhex(panel[middle]["book"])))]
        outcomes = []
        for offset, sign in ((0, 1), (1, -1)):
            events = []
            for d, u in enumerate(CLOCKS):
                event, value = observation(u, 2 + delay + 2 * d + offset, closings)
                assert value == (sign if arm == "both" else 0)
                events.append(event)
            past = [reachable(before, vertex) for vertex in events]
            future = [reachable(after, vertex) for vertex in events]
            assert all(p & f == {v} for p, f, v in zip(past, future, events))
            adjacent = [events[i + 1] in future[i] for i in range(2)]
            whole = events[2] in future[0]
            assert whole
            shared = future[0] & past[2]
            common_words = [i for i, v in enumerate(middle_words, 1) if v in shared]
            inscribed = [i for i, v in enumerate(ticks[middle], 1) if v in shared]
            if sign > 0:
                assert adjacent == [True, True]
                shift = 6 * delay
                last_shared = 26 if arm == "both" else 21
                assert common_words == list(range(17 + shift, last_shared + shift + 1))
                assert inscribed == [4 + delay]
                dates = [interval(p, f, ticks[middle]) for p, f in zip(past, future)]
                assert dates == [(1+delay,4+delay),(4+delay,5+delay),(4+delay,7+delay)]
                if arm == "both":
                    centre = 65180
                    receipts = [t for t in original["early"] if int(t[1]) == centre]
                    assert len(receipts) == 2
                    cut = original["cut"][str(centre)]
                    book = bytes.fromhex(panel[centre]["book"])
                    for i, t in enumerate(receipts, cut):
                        assert book[i] == t[3] and (centre, i) in past[0]
            outcomes.append((adjacent, len(common_words)))
        if arm == "both":
            assert outcomes[1] == ([False, False], 0)
        print(f"{key}: {len(panel)} local books, {matched} paired payments; "
              f"{outcomes[0][1]} middle words between crest dates, "
              f"{outcomes[1][1]} between trough dates.")


if __name__ == "__main__":
    assert __debug__
    run()
