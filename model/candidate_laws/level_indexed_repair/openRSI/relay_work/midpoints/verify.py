"""Read the whole signed archive without the settlement engine or its clock."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "design.py"))
LIMITS = run_path(str(HERE / "limits.py"))
T = run_path(str(HERE / "timing.py"))
ANCHORS = run_path(str(HERE / "anchors.py"))
SHA = "8fd47338bcbc5292f71ad15d45a6e518e3e5598260fb6d283ef3f424c17c07e4"


def match(layout, books, sink):
    issued, received = defaultdict(bytearray), defaultdict(bytearray)
    assert layout.keys() == books.keys()
    for u, word in books.items():
        doors, slots = layout[u]
        for x in word:
            code = x % 8
            if code < 3:
                v = doors[code]
                if v != sink:
                    issued[u, v].append(x >> 3)
            else:
                assert 3 <= code <= 5 and slots[code - 3] in books
                received[slots[code - 3], u].append(x >> 3)
    assert issued == received
    return sum(map(len, received.values()))


def calibrate(layout, blank, sink, reverse):
    """Learn working contacts and the two local orders from the muted first exchange."""
    graph, intake, block = {}, {}, {}
    for u, word in blank.items():
        assert max(word) < 6
        doors, slots = layout[u]
        first = word.index(3) if u % 2 == 0 else 0
        stop = first
        while word[stop] >= 3:
            stop += 1
        start = stop if u % 2 else 0
        assert first == (0 if u % 2 else 3)
        issues = word[start:start+3]
        assert list(issues) == [(issues[0]+j) % 3 for j in range(3)]
        order = [doors[d] for d in issues if doors[d] != sink]
        assert order == [slots[c-3] for c in word[first:stop]]
        assert len(set(order)) == len(order) in (2, 3)
        assert slots == order + [-1]*(3-len(order))
        graph[u], intake[u] = set(order), order
        block[u] = word[:3+len(order)]
    for u, adj in graph.items():
        assert all(u in graph[v] and (u-v) % 2 for v in adj)
    arrows = M["orientation"](graph, reverse)
    for u, row in intake.items():
        flags = [v in arrows[u] for v in row]
        assert flags[0] is False and flags[-1] is True and flags == sorted(flags)
        door, planned = M["rotation"](layout[u][0], sink, arrows[u])
        assert planned == row and block[u][-3 if u % 2 else 0] == door
    return graph, intake, block, arrows


def local_dials(layout, books, intake, count):
    """Compare the two readings on each arm without dating any delivery."""
    for u, row in intake.items():
        doors, slots = layout[u]
        traces = {v: [[], []] for v in row}
        credit = debit = 0
        for x in books[u]:
            d = x % 8
            if d < 3:
                v = doors[d]
                debit += 1
            else:
                v = slots[d-3]
                credit += 1
            if v in traces:
                traces[v][int(d >= 3)].append((credit, debit))
        for issues, receipts in traces.values():
            assert min(len(issues), len(receipts)) >= count
            for k in range(1, count):
                for i, unit in enumerate((len(row), 3)):
                    delta = sum(t[k][i] - t[0][i] for t in (issues, receipts))
                    assert delta == 2*k*unit


def cover(arrows, intake):
    """For every station give a closed directed walk through its extreme arms."""
    size = {}
    for u, row in intake.items():
        pred, succ = row[0], row[-1]
        assert u in arrows[pred] and succ in arrows[u]
        size[u] = 2 + M["distances"](arrows, succ)[pred]
    return size


def forecasts(writers, graph, intake, count):
    for j, source in enumerate(writers):
        distance = M["distances"](graph, source)
        for u, d in distance.items():
            if not d:
                continue
            k = (d + 1)//2
            assert k < count
            row = intake[u]
            arms = [v for v in row if distance[v] == d-1]
            credit = (k-1)*len(row) + 1 + row.index(arms[0])
            yield (u, j), (k, credit, tuple(arms))


def response(books, single, u, bit, row, forecast):
    k, credit, expected = forecast
    word = books[u]
    receipts = [j for j, x in enumerate(word) if x % 8 >= 3]
    first = receipts[credit-1]
    assert word[:first] == single[u][:first]
    assert (word[first] >> 3) & bit
    assert (word[first] ^ single[u][first]) == (bit << 3)
    assert all(not ((x >> 3) & bit) for x in word[:first])
    group = receipts[(k-1)*len(row):k*len(row)]
    actual = tuple(row[word[i] % 8 - 3] for i in group if (word[i] >> 3) & bit)
    assert actual == expected


def check_cut(graph, intake, blocks, full, short, count):
    cut = min(u for u, adj in graph.items() if not u % 2 and len(adj) == 2)
    v = intake[cut][-1]
    for u, block in blocks.items():
        end = (count-1)*len(block)
        assert short[u][:end] == full[u][:end]
    # The cut worker receives before it can record the missing third issue.
    i = (count-1)*len(blocks[cut]) + 2
    assert short[cut][:i] == full[cut][:i]
    assert full[cut][i] % 8 < 3 <= short[cut][i] % 8
    # Its odd neighbour has the selected intake before its next issue.
    start = (count-1)*len(blocks[v])
    end = start + len(intake[v]) - 1
    assert short[v][end] % 8 < 3
    want = [x for x in full[v][start:end+1] if intake[v][x % 8-3] != cut]
    assert short[v][start:end] == bytes(want)
    return cut, v


def compare(item):
    level, rev, sink, writers, raw_layout, records = item
    layout = {int(u): row for u, row in raw_layout.items()}
    banks, totals = {}, Counter()
    for mask, less, fingerprint, raw in records:
        assert len(fingerprint) == 64 and (mask, less) not in banks
        books = banks[mask, less] = {int(h): bytes.fromhex(w) for h, w in raw.items()}
        totals["tickets"] += match(layout, books, sink)
    assert len(banks) == 8
    graph, intake, blocks, arrows = calibrate(layout, banks[0, False], sink, rev)
    assert len(graph) == {0: 38, 1: 158}[level]
    assert len(writers) == len(set(writers)) == 5 and all(not v % 2 for v in writers)
    count = M["target"](graph, writers)
    full = banks[31, False]
    local_dials(layout, full, intake, count)
    for (_, less), books in banks.items():
        if not less:
            for u, block in blocks.items():
                sample = books[u][:len(block)*count]
                assert bytes(x % 8 for x in sample) == block*count
    costs = sum(M["funding"](u, len(row), count) for u, row in intake.items())
    cut = check_cut(graph, intake, blocks, full, banks[31, True], count)
    prediction = dict(forecasts(writers, graph, intake, count))
    for (u, j), report in prediction.items():
        bit = 1 << j
        response(full, banks[31 ^ bit, False], u, bit, intake[u], report)
        totals["contrasts"] += 1
        totals["several"] += len(report[2]) > 1
    walks = cover(arrows, intake)
    LIMITS["measure"](graph, intake, walks)
    print(level, rev, count, costs, cut, max(walks.values()), dict(totals))
    doors = {u: [layout[u][0][d] for d in block if d < 3] for u, block in blocks.items()}
    return prediction, graph, arrows, totals, intake, count, doors


def check():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    rows = json.loads(raw)
    other_raw = decompress((HERE / "order.json.gz").read_bytes())
    assert sha256(other_raw).hexdigest() == "ae1985c23f4eae1fbdd96ebf108557bdbaaf36ca91787187f325b5a7db46a4df"
    controls = json.loads(other_raw)
    assert len(controls) == 2
    assert [r[:2] for r in rows] == [[n, rev] for n in (0, 1) for rev in (False, True)]
    for i in (0, 2):
        a, graph, forward, counts, order, count, doors = compare(rows[i])
        b, second, backward, more, rev_order, other_count, rev_doors = compare(rows[i+1])
        assert second == graph and all(backward[u] == graph[u] - forward[u] for u in graph)
        assert a.keys() == b.keys() and count == other_count
        for issue, receipt in ((0, 1), (1, 0), (1, 1), (2, 5)):
            cycle = T["sensitivity"](graph, order, rev_order, forward,
                                     doors, rev_doors, issue, receipt)
        print("sharp cycle", cycle)
        T["calendars"](graph, count)
        ANCHORS["verify"](count)
        LIMITS["read_control"](rows[i], controls[i//2], a, match)
        changed = 0
        for key, (k, credit, arms) in a.items():
            other, rank, contacts = b[key]
            assert k == other and set(arms) == set(contacts)
            changed += credit != rank
        print(len(a), "matched forecasts,", changed, "rank changes", dict(counts + more))
        assert (len(a), changed, counts + more) == (
            (185, 145, Counter(tickets=30027, contrasts=370, several=146)) if not i
            else (785, 651, Counter(tickets=660825, contrasts=1570, several=706))
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
