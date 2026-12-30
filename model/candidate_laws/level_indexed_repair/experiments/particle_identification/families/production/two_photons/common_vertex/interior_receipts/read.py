"""Reconstruct paid order, source bounds and detector sales using only the signed books."""

from collections import Counter, defaultdict
from graphlib import TopologicalSorter
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "read.py"))
load = PARENT["load"]


def join(first, last):
    return {k: first.get(k, "") + last.get(k, "") for k in first.keys() | last.keys()}


def ledger(frame, sites, chart):
    """An event is (station index, one-based ordinal since the cut)."""
    sent, heard = defaultdict(list), defaultdict(list)
    before, outgoing = {}, {}
    for name, raw in frame.items():
        u = int(name)
        doors, payers = chart[str(sites[u])]
        for k, word in enumerate(bytes.fromhex(raw), 1):
            event = u, k
            before[event] = {(u, k - 1)} if k > 1 else set()
            assert 0 <= word < 6
            if word < 3:
                v = sites.index(doors[word])
                sent[u, v].append(event)
                outgoing[event] = v
            else:
                v = sites.index(payers[word - 3])
                heard[v, u].append(event)
    assert sent.keys() == heard.keys()
    source = {}
    for bond in sent:
        for issue, receipt in zip(sent[bond], heard[bond], strict=True):
            before[receipt].add(issue)
            source[receipt] = issue
    ancestors = {}
    for e in TopologicalSorter(before).static_order():
        ancestors[e] = set(before[e])
        for parent in before[e]:
            ancestors[e].update(ancestors[parent])
    return ancestors, source, outgoing


def source_bound(frame, sites, chart, stock, vertex):
    ancestors, source, outgoing = ledger(frame, sites, chart)
    # Explicit chain cover. At a vacant station the first arrival becomes its reserve.
    resident = [min(1, x) for x in stock]
    labels = [[(i, k) for k in range(1, x)] for i, x in enumerate(stock)]
    histories = {(i, k): [] for row in labels for i, k in row}
    in_flight = {}
    for e in ancestors:
        u = e[0]
        if e in outgoing:
            assert labels[u]
            label = labels[u].pop()
            in_flight[e] = label
        else:
            label = in_flight.pop(source[e])
            if resident[u]:
                labels[u].append(label)
            else:
                resident[u] = 1
        history = histories[label]
        assert not history or history[-1] in ancestors[e]
        history.append(e)
    assert not in_flight
    # Use distinct working receivers. Terminal and meeting pages remain in the
    # order calculation and can establish comparability between candidate receipts.
    internal = sorted(e for e in source if e[0] < 6 and e[0] != vertex)
    incomparable = [
        (x, y)
        for x, y in combinations(internal, 2)
        if x[0] != y[0] and x not in ancestors[y] and y not in ancestors[x]
    ]
    direct = [p for p in incomparable if all(source[t][0] == vertex for t in p)]
    assert not incomparable or len(histories) >= 2
    return incomparable, direct


def main():
    records = load(PARENT["standard"]["PAIRED"] / "books.json.gz")
    original = load(HERE.parent / "controls.json.gz")
    interventions = load(HERE / "books.json.gz")
    enrolled = {k for k, (enc, _) in original.items() if enc}
    assert len(enrolled) == 210 and enrolled == interventions["delays"].keys()
    sites, chart = records["sites"], records["chart"]
    weights = PARENT["signed"]["effective_meter"](sites[:12])
    baseline = [1] * 6 + [0] * 18
    census = Counter()
    for key in sorted(enrolled):
        opening, axis = map(int, key.split("/"))
        enc = original[key][0]
        v, prefix = enc["worker"], enc["prefix"]
        first, second = axis, axis + 3
        full = records["pairs"][opening][PARENT["pairs"].index((first, second))]
        start = baseline.copy()
        start[first] += 1
        start[second] += 1
        both, meetings, _ = PARENT["decode"](prefix, start, sites, chart)
        assert len(meetings) == 1 and meetings[0][0] == v
        expected = baseline.copy()
        expected[v] += 2
        assert both == expected
        single = both.copy()
        single[v] -= 1
        one, two = enc["substitutes"]
        assert PARENT["tail"](full, prefix) == two
        pair, direct = source_bound(two, sites, chart, both, v)
        assert bool(pair) == bool(direct)
        unary, _ = source_bound(one, sites, chart, single, v)
        endpoints, _, _ = PARENT["decode"](two, both, sites, chart)
        ends = PARENT["endpoints"](endpoints, 2)
        assert PARENT["assays"](enc["assays"], sites, chart) == ends
        whole = {weights[6 + i] for i in ends} == {-1, 1}
        census["both"] += bool(pair)
        census["one"] += bool(unary)
        census["opposite signed whole pair"] += whole
        census["both and opposite"] += bool(pair) and whole
        before, after = interventions["delays"][key]
        half, _, _ = PARENT["decode"](before, single, sites, chart)
        assert before == one
        PARENT["endpoints"](half, 1)
        assert not source_bound(before, sites, chart, single, v)[0]
        half[v] += 1
        end, _, _ = PARENT["decode"](after, half, sites, chart)
        assert end == endpoints and not source_bound(after, sites, chart, half, v)[0]
        identical = join(before, after) == two
        census["delayed identical"] += identical
        census["delayed identical among witnessed"] += identical and bool(pair)
        if key != "216/2":
            continue
        assert identical and whole
        events = direct[0]
        print(
            "Opening 216/2, meeting and internal absolute page numbers:",
            (sites[v], meetings[0][1]),
            [
                (sites[u], k + len(bytes.fromhex(prefix.get(str(u), ""))))
                for u, k in events
            ],
        )
        assert sorted(u for u, _ in events) == [0, 2] and len(direct) == 1
        assert {6 + i for i in ends} == {6, 11}
        gates = interventions["gates"]
        assert gates.keys() == {"none", "0", "2", "0,2"}
        for name, observation in gates.items():
            held = set() if name == "none" else set(map(int, name.split(",")))
            assert held == set(map(int, observation["held"]))
            for u in held:
                absolute = observation["held"][str(u)]
                rel = absolute - len(bytes.fromhex(prefix.get(str(u), "")))
                station = bytes.fromhex(observation["first"][str(u)])
                assert rel == 1 and len(station) == 1 and 3 <= station[0] < 6
            caught = PARENT["assays"](observation["parked_sales"], sites, chart)
            assert set(caught) == {0, 5} - {({0: 0, 2: 5})[u] for u in held}
            restored = PARENT["assays"](observation["restored_sales"], sites, chart)
            assert restored == ends
            mid, _, _ = PARENT["decode"](observation["first"], both, sites, chart)
            for u in held:
                assert mid[u] == 2
                mid[u] -= 1
            assert PARENT["endpoints"](mid, 2 - len(held)) == caught
            for u in held:
                mid[u] += 1
            end, _, _ = PARENT["decode"](observation["last"], mid, sites, chart)
            assert (
                end == endpoints
                and join(observation["first"], observation["last"]) == two
            )
            print(
                "held",
                name,
                "one-grant sales",
                [sites[6 + i] for i in caught],
                "restored",
                [sites[6 + i] for i in restored],
            )
    assert (
        census["both"],
        census["one"],
        census["opposite signed whole pair"],
        census["both and opposite"],
    ) == (63, 0, 63, 20)
    assert (
        census["delayed identical"],
        census["delayed identical among witnessed"],
    ) == (210, 63)
    print(dict(census))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
