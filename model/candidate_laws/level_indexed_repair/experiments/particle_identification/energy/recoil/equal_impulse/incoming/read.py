"""Reconstruct every paid path under all locally compatible funding assignments."""

from collections import Counter, defaultdict
from graphlib import TopologicalSorter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def follow(trial, near, priority, origin, outer_h, outer_pilot, inner_pilot, driver):
    pages = {int(u): bytes.fromhex(b) for u, b in trial["pages"].items()}
    order, event, tx, rx = {}, {}, {}, {}
    incoming = defaultdict(list)
    outgoing = defaultdict(list)
    grants = defaultdict(list)
    for reason, rows in trial["grants"]:
        for u, c, d, n in rows:
            assert sum(w >= 3 for w in pages[u][: c + d]) == c
            assert sum(w < 3 for w in pages[u][: c + d]) == d
            if u == origin:
                name = "target" if reason == "target" else "in-clock"
            elif u == outer_h:
                name = "out-clock"
            else:
                assert u == driver and reason == "2027 first receipt"
                name = "driver"
            grants[u, c + d].extend([name] * n)
    for u, book in pages.items():
        sent, received = Counter(), Counter()
        for i, w in enumerate(book):
            node = (u, i)
            assert w < 6
            order[node] = [(u, i - 1)] if i else []
            if w < 3:
                v = near[u][w]
                sent[v] += 1
                ticket = (u, v, sent[v])
                assert ticket not in tx
                tx[ticket] = node
                event[node] = ("paid", ticket)
                outgoing[u].append(v)
            else:
                v = priority[u][w - 3]
                received[v] += 1
                ticket = (v, u, received[v])
                assert ticket not in rx
                rx[ticket] = node
                event[node] = ("received", ticket)
                incoming[u].append(v)
    assert tx.keys() == rx.keys()
    for ticket, r in rx.items():
        order[r].append(tx[ticket])
    holders = defaultdict(list)
    flying = {}
    paths = {}
    for node in TopologicalSorter(order).static_order():
        u, _ = node
        for name in grants.pop(node, []):
            holders[u].append(name)
            paths.setdefault(name, [u])
        kind, ticket = event[node]
        if kind == "paid":
            # Contract the two indistinguishable units in each initial clock budget.
            # Their separate names start on the first actual pilot and clearing edges.
            assert len(set(holders[u])) == 1, (node, holders[u])
            name = holders[u].pop()
            if (u, name) in ((origin, "in-clock"), (outer_h, "out-clock")):
                first = inner_pilot[1] if u == origin else outer_pilot[1]
                if ticket[1] != first:
                    name += "-clearing"
                    paths[name] = [u]
            flying[ticket] = name
        else:
            name = flying.pop(ticket)
            holders[u].append(name)
            paths[name].append(u)
    assert not grants and not flying
    return paths, incoming, outgoing


def main():
    data = load(HERE / "books.json.gz")
    base = load(HERE.parent / "books.json.gz")
    incoming = data["incoming"]
    signal, lead = incoming["science"], incoming["lead"]
    h, f = signal[0], signal[-1]
    near = {int(u): v for u, v in data["near"].items()}
    priorities = {int(u): v for u, v in data["priority"].items()}
    old_near = {int(u): v for u, v in base["near"].items()}
    old_priority = {int(u): v for u, v in base["priority"].items()}
    old_follow = run_path(str(HERE.parents[1] / "read.py"))["follow"]
    old = {}
    for port in (0, 2, 4):
        cases, ambiguity, *_ = old_follow(
            base["trials"][f"1/{port}/0"], old_near, old_priority
        )
        assert len(cases) == 1 and not ambiguity
        old[port] = cases[0][1]
    outcomes = defaultdict(set)
    for key, trial in data["trials"].items():
        q, when, n, outer, length, flip, cut = key.split("/")
        port = int(q)
        pilot = incoming["pilots"][n]
        line = data["lines"][q]
        op = line["pilots"][length]
        os = line["signal"]
        oh, of = os[0], os[-1]
        priority = priorities.copy()
        if flip == "1":
            for u in (f, of):
                if u in priority:
                    priority[u] = priority[u][::-1]
        driver = {0: None, 2: 1835, 4: 1875}[port]
        path, ins, outs = follow(trial, near, priority, h, oh, op, pilot, driver)
        first = ins[f].index(signal[-2])
        assert ins[f][1 - first] == pilot[-2]
        assert outs[h] == (
            [pilot[1], incoming["sourceDump"], signal[1]]
            if when == "early"
            else [signal[1], pilot[1]]
        )
        if when == "early":
            assert path["in-clock-clearing"] == [h, incoming["sourceDump"]]
        assert path["in-clock"][: len(pilot)] == pilot
        records = {name: (u, c, d) for name, u, c, d in trial["triggers"]}
        if when == "early":
            assert records["target"] == (incoming["sourceDump"], 1, 0)
        else:
            assert records["incoming reference"] == (h, 0, 1)
        if cut == "1":
            assert path["target"] == signal and path["in-clock"] == pilot
            assert not outs[f] and "driver" not in path
            outcomes["incoming", when, int(n)].add(first)
            continue
        assert first == int(int(n) == 8)
        outcomes["incoming", when, int(n)].add(first)
        assert path["target"] == signal + lead[1:] + list(old[port][0][1:]) + os
        if driver or outer == "early":
            assert records["2027 first receipt"] == (2027, 1, 0)
        if driver:
            assert path["driver"] == list(old[port][1])
        assert ins[2027] == [lead[-2]] and outs[2027] == [2004]
        assert path["out-clock"] == op
        if outer == "early":
            assert outs[oh] == [op[1], line["trap"], os[1]]
            assert path["out-clock-clearing"] == [oh, line["trap"], line["dump"]]
        else:
            assert outs[oh] == [os[1], op[1]]
            assert records["outgoing target issue"] == (oh, 1, 1)
        bounced = pilot[-2] if first else signal[-2]
        assert path["in-clock"] == pilot + [
            bounced,
            incoming["returnDump"][str(bounced)],
        ]
        second = ins[of].index(os[-2])
        assert ins[of][1 - second] == op[-2]
        outcomes[port, outer, int(length)].add(second)
    assert len(data["trials"]) == 108
    for when, n, expected in [
        ("late", 8, {1}),
        ("early", 18, {0}),
        ("late", 12, {0, 1}),
        ("early", 16, {0, 1}),
    ]:
        assert outcomes["incoming", when, n] == expected
    for port in (0, 2, 4):
        assert outcomes[port, "late", 4] == {1}
        assert outcomes[port, "late", 6] == {0, 1}
        assert outcomes[port, "early", 24] == {0}
    assert outcomes[2, "early", 18] == {0} and outcomes[4, "early", 18] == {0, 1}
    print(
        "Verified 104 continuous funding paths, 4 incoming tie controls and every bilateral ticket."
    )
    print(
        "Incoming: later 8 strictly inside; earlier 18 strictly outside. Late 12 and early 16 tie."
    )
    print("Outgoing all three arms: later 4 inside; earlier 24 outside; later 6 tie.")


if __name__ == "__main__":
    assert __debug__
    main()
