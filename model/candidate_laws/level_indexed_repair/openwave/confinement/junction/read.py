"""Decode both ends and certify the lower bound from an independent contact survey."""

import argparse
from collections import Counter, deque
from itertools import combinations
import gzip
import json
import runpy
from pathlib import Path

HERE = Path(__file__).resolve().parent
GATE = 5


def survey(panel):
    priority = panel["priority"]
    chart = []
    for site in range(len(priority)):
        by_door = {}
        for window in panel["calibration"][str(site)]:
            (door,) = bytes.fromhex(window[str(site)])
            assert 0 <= door < 3 and door not in by_door
            recipients = [int(key) for key in window if int(key) != site]
            assert len(recipients) <= 1
            other = recipients[0] if recipients else None
            if other is not None:
                (word,) = bytes.fromhex(window[str(other)])
                assert 3 <= word < 6 and priority[other][word - 3] == site
            by_door[door] = other
        chart.append([by_door[i] for i in range(3)])
    assert all(
        site in chart[v]
        for site, ports in enumerate(chart)
        for v in ports
        if v is not None
    )
    return chart


def transfers(books, chart, priority):
    sent, received = Counter(), Counter()
    for key, tape in books.items():
        site = int(key)
        for word in bytes.fromhex(tape):
            assert 0 <= word < 6
            if word < 3:
                sent[site, chart[site][word]] += 1
            else:
                received[priority[site][word - 3], site] += 1
    assert sent == received  # requires every counted issue to reach a working recipient
    return sent


def distances_from(site, chart, missing=None):
    distance = {site: 0}
    queue = deque([site])
    while queue:
        u = queue.popleft()
        for v in chart[u]:
            if (
                v is not None
                and v not in distance
                and (missing is None or {u, v} != missing)
            ):
                distance[v] = distance[u] + 1
                queue.append(v)
    assert len(distance) == len(chart)
    return distance


def divergence(counts):
    b = Counter()
    for (u, v), value in counts.items():
        b[u] += value
        b[v] -= value
    return {v: q for v, q in b.items() if q}


def response(panel):
    chart = survey(panel)
    priority = panel["priority"]
    distance = [distances_from(i, chart) for i in range(len(chart))]
    table = {}
    for key, case in panel["trials"].items():
        triple = list(map(int, key.split("-")))
        costs = [sum(distance[u][j] for u in triple) for j in range(len(chart))]
        minimum = min(costs)
        assert costs[GATE] == minimum
        pairs = [(u, v, distance[u][v]) for u, v in combinations(triple, 2)]
        for u, v, d in pairs:
            raw = panel["pairs"][f"{u}-{v}"]
            observed = transfers(raw["arrival"], chart, priority)
            assert divergence(observed) == {u: 1, v: -1} and observed.total() == d
            assert transfers(raw["withdrawal"], chart, priority).total() == 1
        reading = {}
        for kind, trial in case.items():
            currents = transfers(trial["arrival"], chart, priority)
            refund = transfers(trial["withdrawal"], chart, priority)
            assert all(u == GATE for u, v in refund)
            credits = sum(n for (u, v), n in currents.items() if v == GATE)
            assert refund.total() == credits
            boundary = divergence(currents)
            assert all(boundary[u] == 1 for u in triple)
            if kind == "full":
                assert boundary == {**dict.fromkeys(triple, 1), GATE: -3}
                assert currents.total() == minimum and set(currents.values()) == {1}
                assert all(currents[v, u] == 0 for u, v in currents)
                assert sorted(refund.values()) == [1, 1, 1]
            else:
                assert kind == "first" and currents.total() == 3
                assert sorted(boundary.values()) == [-1, -1, -1, 1, 1, 1]
            reading[kind] = {
                "payments": currents.total(),
                "withdrawals": refund.total(),
                "incomingAtGate": [
                    priority[GATE][w - 3]
                    for w in bytes.fromhex(trial["arrival"].get(str(GATE), ""))
                ],
                "extraEndpoints": sorted(
                    v for v in boundary if boundary[v] % 3 and v not in triple
                ),
            }
        table[key] = {
            "pairCosts": [d for _, _, d in pairs],
            "certifiedMinimum": minimum,
            "minimizingJunctions": [
                i for i, cost in enumerate(costs) if cost == minimum
            ],
            **reading,
        }
    assert panel["blank"] == {"arrival": {}, "withdrawal": {}}
    assert sorted(v["certifiedMinimum"] for v in table.values()) == [6, 7]
    assert all(row["pairCosts"] == [4, 4, 4] for row in table.values())
    return table


def scale_readings(raw, panel):
    chart = survey(panel)
    priority = panel["priority"]
    surveyed = distances_from(GATE, chart)
    histogram = Counter()
    for key, trial in raw["pairs"].items():
        site = int(key)
        outward = transfers(trial["arrival"], chart, priority)
        assert divergence(outward) == {site: 1, GATE: -1}
        assert outward.total() == surveyed[site]
        assert transfers(trial["withdrawal"], chart, priority).total() == 1
        histogram[outward.total()] += 1
    assert len(raw["pairs"]) == len(chart) - 1
    loops = {}
    for key, trial in raw["loops"].items():
        counts = transfers(trial["arrival"], chart, priority)
        assert not divergence(counts)
        edges = {tuple(sorted(edge)) for edge in counts}
        active = sum((counts[u, v] - counts[v, u]) % 3 != 0 for u, v in edges)
        cost = transfers(trial["withdrawal"], chart, priority)
        assert cost.total() == 1 and all(u == GATE for u, v in cost)
        loops[key] = [counts.total(), active, cost.total()]
    assert loops == {"held": [0, 0, 1], "backtrack": [2, 0, 1], "cycle": [8, 8, 1]}
    # A shortest simple cycle through an edge is one longer than the
    # shortest replacement path after removing that edge.
    girth = min(
        1 + distances_from(u, chart, {u, v})[v]
        for u, ports in enumerate(chart)
        for v in ports
        if v is not None and u < v
    )
    assert girth == loops["cycle"][1]
    return {
        "ranges": {str(d): n for d, n in sorted(histogram.items())},
        "loops": loops,
        "workingGirth": girth,
    }


def analyze():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    tables = {name: response(panel) for name, panel in data.items()}
    assert survey(data["ordinary"]) == survey(data["reversed"])
    for key, row in tables["ordinary"].items():
        other = tables["reversed"][key]
        for stage in ("full", "first"):
            for name in ("payments", "withdrawals", "extraEndpoints"):
                assert row[stage][name] == other[stage][name]
    scales = json.loads(gzip.decompress((HERE / "scale-books.json.gz").read_bytes()))
    scale = scale_readings(scales["ordinary"], data["ordinary"])
    assert scale == scale_readings(scales["reversed"], data["reversed"])
    return {**tables, "scale": scale}


def replay(tables):
    a, b = (tables["ordinary"][k] for k in ("3-7-19", "0-2-24"))

    def values(**entries):
        return [
            {"label": k.replace("_", " "), "value": str(v)} for k, v in entries.items()
        ]

    tomography = HERE / "tomography"
    reader = runpy.run_path(str(tomography / "read.py"))
    price_frame = reader["card"](reader["check"]())
    assert price_frame == json.loads((tomography / "card.json").read_text())
    return {
        "id": "junction-work",
        "title": "What do three sources cost at one junction?",
        "rows": ["OW-13", "OW-22"],
        "preparation": "On the complete Level 0 sphere each working register starts with one resident. The same doors point toward junction 5 for both triples.",
        "scope": "Certified minimum paid contacts for the recorded boundary modulo three. Physical colour, energy, and proper distance still require calibration.",
        "frames": [
            {
                "label": "Calibrate the six pairs",
                "observer": "The 38 working observers",
                "clock": "Each paid contact matches the sender’s issue to one receiving credit.",
                "substrate": "Survey each working door with a single payment. For each pair steer a separate unit to the waiting partner.",
                "reading": "All six single-grant trials reach their partners in four payments apiece. The paired contact surveys give the same distances.",
                "values": values(
                    First_triple=", ".join(map(str, a["pairCosts"])),
                    Second_triple=", ".join(map(str, b["pairCosts"])),
                ),
            },
            {
                "label": "Meet at the same junction",
                "observer": "Observer 5 and the working payers",
                "clock": "5 opens its payout after its third receipt.",
                "substrate": "Inject one grant at each of three sources and let all working sites except 5 pay. Repeat with three different sources on the same mounting.",
                "reading": "The common boundary test requires all three source sites to be connected. Both preparations reach the smallest possible payment count, and the two minima differ.",
                "values": values(
                    Payments_from_3_7_19=a["full"]["payments"],
                    Payments_from_0_2_24=b["full"]["payments"],
                ),
            },
            {
                "label": "Price the deposit and change the boundary",
                "observer": "Observer 5 and its three neighbours",
                "clock": "After the third receipt 5 pays to its first refusal. Each neighbour records one withdrawal.",
                "substrate": "On fresh copies stop propagation after just the initial issue at each source. Look for the resulting local endpoints.",
                "reading": "Both complete preparations buy three withdrawals. Stopping early gives three payments for each triple but leaves three additional nonzero endpoints.",
                "values": values(
                    Full_withdrawals=f"{a['full']['withdrawals']} / {b['full']['withdrawals']}",
                    Early_withdrawals=f"{a['first']['withdrawals']} / {b['first']['withdrawals']}",
                ),
            },
            {
                "label": "Price a closed circuit",
                "observer": "Observer 5 and the seven relays",
                "clock": "The travelling grant returns on 5’s first new receipt, after which 5 pays to refusal.",
                "substrate": "Compare the eight-edge circuit with one backtrack and the same grant held at 5. Use independent runs from all other working sites for the pair-range comparison.",
                "reading": "The full loop leaves a net payment on eight edges; the backtrack leaves none. All three leave one affordable withdrawal at 5. On every source-to-5 path the minimum number of payments equals its contact distance.",
                "values": values(
                    Route_debits="0 / 2 / 8",
                    Edges_with_net_residue="0 / 0 / 8",
                    Withdrawals_at_5="1 / 1 / 1",
                    Pair_sources=sum(tables["scale"]["ranges"].values()),
                ),
            },
            price_frame,
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    tables = analyze()
    for name, doc in (("readings.json", tables), ("replay.json", replay(tables))):
        raw = json.dumps(doc, indent=2) + "\n"
        path = HERE / name
        if args.record:
            with path.open("x") as f:
                f.write(raw)
        assert path.read_text() == raw
    print(
        "All six pair distances are four. The two triple minima are six and seven. Both junctions buy three tasks."
    )
