"""Check a single observer's causal time bracket without synchronizing another clock."""

from collections import Counter
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MOTION = next(p for p in HERE.parents if p.name == "source_motion")
M = run_path(str(MOTION / "read.py"))
load = M["load"]


def ordered(words, chart):
    parents = {}
    events = {}
    sends, heard = {}, {}
    for label, raw in words.items():
        h = int(label)
        ordinal = Counter()
        for i, byte in enumerate(bytes.fromhex(raw), 1):
            tag, op = divmod(byte, 8)
            assert op < 6
            inc = op >= 3
            peer = chart[label]["incoming" if inc else "doors"][op % 3]
            assert peer is not None
            door = (peer, h) if inc else (h, peer)
            ordinal[door] += 1
            key = (*door, ordinal[door])
            endpoint = (h, i)
            parents[endpoint] = [(h, i - 1)] if i > 1 else []
            (heard if inc else sends)[key] = endpoint
            events[endpoint] = (inc, key, tag)
    assert sends.keys() == heard.keys()
    for key, node in heard.items():
        other = sends[key]
        assert events[other][2] == events[node][2]
        parents[node].append(other)
    return parents, events, sends, heard


def future(parents, start):
    seen = set()
    for node in TopologicalSorter(parents).static_order():
        if node == start or any(v in seen for v in parents[node]):
            seen.add(node)
    return seen


def bracket(shot, mode, chart, sources):
    row = shot[mode]
    x, y, z = shot["stations"]
    mx, my, mz = shot["motors"]
    parents, events, sends, heard = ordered(row["words"], chart)
    ledger = row["ledger"]
    marks = {}
    motor_occ = Counter()
    remove = set()
    for i in range(0, len(ledger), 3):
        group = ledger[i : i + 3]
        m = group[0][0]
        assert (
            all(e[0] == m for e in group)
            and [e[1] for e in group] == chart[str(m)]["doors"]
        )
        for _, v, credit, debit in group:
            motor_occ[m, v] += 1
            key = m, v, motor_occ[m, v]
            ack = heard[key]
            assert ack[0] == v
            remove.update((sends[key], ack))
            if m == mx and v == x:
                marks[motor_occ[m, v]] = ack
    assert len(marks) == (24 if mode == "extended" else 10)
    assert all(
        len([1 for e in ledger if e[0] == m and e[1] == v])
        == (24 if (mode == "extended" and m == mx) else 10)
        for m in (mx, my, mz)
        for v in chart[str(m)]["doors"]
    )
    route = None
    if mode != "report":
        residual = {}
        for name, tape in row["words"].items():
            h = int(name)
            b = bytes(
                w for i, w in enumerate(bytes.fromhex(tape), 1) if (h, i) not in remove
            )
            if b:
                residual[name] = b.hex()
        route = M["flight"](x, residual, chart)
        assert route[:3] == [x, y, z]
    depart = sends[x, y, 1]
    middle = heard[x, y, 1]
    land = heard[y, z, 1]
    assert land in future(parents, middle) and middle in future(parents, depart)
    # The order includes only actual issue-to-receipt and consecutive local events.
    # Neither the service half nor another apparatus's motor index is an ordering edge.
    later = future(parents, land)
    start = max(k for k, n in marks.items() if n[1] < depart[1])
    stop = min((k for k, n in marks.items() if n in later), default=None)
    xs = sorted(n for n in later if n[0] == x)
    first = xs[0] if xs else None
    tagged = None
    if mode == "report":
        z_in = next(
            n for tk, n in heard.items() if tk[:2] == (z, y) and events[n][2] & 8
        )
        tagged = next(
            n for tk, n in heard.items() if tk[:2] == (y, x) and events[n][2] & 16
        )
        assert z_in in later and tagged in future(parents, z_in)
        assert row["actions"][0][:3] == [z, 3, "arrival at Z"] and row["actions"][1][
            :3
        ] == [y, 3, "direct marked receipt at Y"]

    def state_at(node):
        if node is None:
            return None
        count = shot["origin"][0] + sum(
            events[(x, i)][0] for i in range(1, node[1] + 1)
        )
        page = next(
            v
            for v in row["x_marks"]
            if v["previous_receipt"] < count <= v["last_clock"][0]
        )
        return (
            page["bids"] == shot["opening_bids"],
            page["source_clocks"] == shot["opening_sources"],
        )

    return (
        start,
        stop,
        (first[1], state_at(first)) if first else None,
        (tagged[1], state_at(tagged)) if tagged else None,
        state_at(marks[stop]) if stop else None,
        route,
    )


def check(data):
    for arm, trials in data["flights"].items():
        for h, shot in trials.items():
            x, _, _ = shot["stations"]
            primary = x != 12
            formed = arm == "C3"
            assert shot["cut_bids"] == shot["opening_bids"]
            assert {src for src in data["sources"] if str(src) in shot["cut"]} == (
                {data["sources"][1]} if formed and not primary else set()
            )
            periods = {}
            routes = {}
            before_tenth = {}
            for mode in ("original", "report", "extended"):
                row = shot[mode]
                assert all(
                    row["words"].get(k, "").startswith(v)
                    for k, v in shot["cut"].items()
                )
                start, stop, first, tagged, mark, route = bracket(
                    shot, mode, data["roster"], data["sources"]
                )
                periods[mode] = stop
                assert start == 3
                if route is not None:
                    routes[mode] = route
                if mode == "report":
                    assert first == tagged and stop == (5 if primary and formed else 6)
                    assert first[1] == (primary or formed, primary)
                    assert mark == (primary, primary)
                    assert row["closing_bids"] != shot["opening_bids"]
                if mode == "extended":
                    mx = shot["motors"][0]
                    assert len(row["actions"]) == 1
                    assert row["actions"][0][:3] == [mx, 42, "tenth motor turn"]
                    assert shot["cut_turns"][0] < 10 and row["actions"][0][4] >= 30
                if mode != "report":
                    assert (first is not None) == formed
                    if first:
                        assert first[1] == (True, primary)
                    assert (row["closing_bids"] == shot["opening_bids"]) == (
                        primary or formed
                    )
                    # The entire observable causal past of X's tenth tick
                    # must agree on the original flight and its funded extension.
                    parents, events, _, heard = ordered(row["words"], data["roster"])
                    tenth = heard[shot["motors"][0], x, 10]
                    seen = {tenth}
                    ordered_nodes = tuple(TopologicalSorter(parents).static_order())
                    for node in reversed(ordered_nodes):
                        if node in seen:
                            seen.update(parents[node])
                    before_tenth[mode] = {node: events[node] for node in seen}
                print(
                    arm,
                    int(h) % 10**6,
                    mode,
                    (
                        f"X{start} < send < arrival < X{stop}; span < {stop - start} X turns"
                        if stop
                        else f"send after X{start}; no later X motor mark in causal future of arrival"
                    ),
                    "first at X / bid intact, sources silent",
                    first,
                    "upper mark / bid intact, sources silent",
                    mark,
                )
            assert (
                routes["original"] == routes["extended"]
                and before_tenth["original"] == before_tenth["extended"]
            )
            assert periods["original"] == (6 if formed and not primary else None)
            assert periods["extended"] == ((12 if primary else 6) if formed else None)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    items = load(HERE / "books.json.gz")
    assert items["14"]["flights"] == items["18"]["flights"]
    check(items["18"])
