"""Derive the transportable parity panel and audit the raw scientific and task receipts."""

import argparse
from collections import Counter
import gzip
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from check_halves import parity_basis  # noqa: E402

N = 38


def span(rows):
    group = {0}
    for value in rows:
        group |= {x ^ value for x in group}
    return group


def calibration(near):
    basis = parity_basis(near)["basisSupports"]
    all_weights = span([sum(1 << u for u in support) for support in basis])
    maximal = sorted(q for q in all_weights if q.bit_count() == 28)
    assert len(all_weights) == 1024 and max(q.bit_count() for q in all_weights) == 28
    assert len(maximal) == 6
    panel = [sum(((q >> u) & 1) << k for k, q in enumerate(maximal)) for u in range(N)]
    hubs = [u for u in range(N) if all(v < N and panel[u] == panel[v] for v in near[u])]
    edges = [
        (u, v) for u in range(N) for v in near[u] if u < v < N and panel[u] == panel[v]
    ]
    assert hubs == [0, 1] and len(edges) == 6
    local = {
        q for q in all_weights if all(((q >> u) ^ (q >> v)) & 1 == 0 for u, v in edges)
    }
    common = {q for q in local if ((q >> 0) ^ (q >> 1)) & 1 == 0}
    assert len(local) == 64 and len(common) == 32 and common == span(maximal)
    assert {
        q
        for q in all_weights
        if all(
            ((q >> u) ^ (q >> v)) & 1 == 0 for u in range(N) for v in near[u] if v < N
        )
    } == {0}
    assert all(panel[u] == 63 for hub in hubs for u in [hub, *near[hub]])
    assert all(x.bit_count() in (4, 6) for x in panel)
    return panel, dict(
        maximalSupports=[[u for u in range(N) if q >> u & 1] for q in maximal],
        panelAtSite=panel,
        commonEdges=edges,
        transferableAssignments=len(local),
        commonUnitAssignments=len(common),
        independentCommonBits=5,
    )


def pages(data):
    return {int(s): bytes.fromhex(w) for s, w in data.items()}


def contacts(data, near, incoming):
    sent, received = [], []
    for u, book in data.items():
        for raw in book:
            door = raw & 7
            if door < 3:
                sent.append((u, near[u][door], raw >> 3))
            else:
                assert door < 6
                received.append((incoming[u][door - 3], u, raw >> 3))
    assert Counter(t for t in sent if t[1] < N) == Counter(received)
    return sent


def fund_and_hand(tickets, donors, panel):
    stock = Counter(donors)
    hands = [0] * N
    for u, v, _ in tickets:
        stock[u] -= 1
        if v < N:
            stock[v] += 1
        hands[u] ^= panel[u] ^ (panel[v] if v < N else 0)
    assert all(n >= 0 for n in stock.values())
    return +stock, hands


def challenge(record, site, count, near, incoming):
    assert record["refusal"] == 8
    tickets = contacts(pages(record["tickets"]), near, incoming)
    assert len(tickets) == count and all(u == site for u, _, _ in tickets)
    return [(a, b) for a, b, _ in tickets]


def run():
    apparatus = json.loads((HERE.parent / "results.json").read_bytes())["runs"][0][
        "apparatus"
    ]
    near = apparatus["near"]
    panel, geometry = calibration(near)
    openings = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert [(r["seed"], r["reverse"]) for r in openings] == [
        (seed, rev)
        for start in (3000, 4000)
        for seed in range(start, start + 64)
        for rev in (False, True)
    ]
    totals = {}
    examples = {}
    for opening in openings:
        seed, reverse = opening["seed"], opening["reverse"]
        block, bank = (
            ("calibration" if seed < 4000 else "held"),
            ("reverse" if reverse else "standard"),
        )
        counts = totals.setdefault(f"{block}/{bank}", Counter())
        counts["settledOpenings"] += 1
        cold = {u: bytes.fromhex(w) for u, w in enumerate(opening["cold"])}
        incoming = [sorted((v for v in row if v < N), reverse=reverse) for row in near]
        cold_tickets = contacts(cold, near, incoming)
        # Four supplied residents initially. Establish exactly one left at every working station.
        assert fund_and_hand(
            cold_tickets, [u for u in range(N) for _ in range(4)], panel
        )[0] == Counter(range(N))
        doors = [
            ((next(x for x in reversed(cold[u]) if x & 7 < 3) & 7) + 1) % 3
            for u in range(N)
        ]
        for rig in opening["setups"]:
            hub = rig["hub"]
            assert not challenge(rig["blank"], hub, 0, near, incoming)
            leaves = near[hub]
            direct = [u for u in leaves if near[u][doors[u]] == hub]
            pairs = list(combinations(direct, 2))
            controls = [
                (v, u)
                for u in direct
                for v in near[u]
                if v != hub and near[v][doors[v]] == u
            ]
            expected = (
                [([u], u) for u in direct]
                + [(list(pair), None) for pair in pairs]
                + [([v], u) for v, u in controls]
            )
            assert [(r["donors"], r["relay"]) for r in rig["runs"]] == expected
            counts["pairs"] += len(pairs)
            counts["singles"] += len(direct)
            counts["external"] += len(controls)
            at_hub = {}
            for r in rig["runs"]:
                donors, relay = r["donors"], r["relay"]
                k = len(donors)
                controls_run = k == 1 and donors[0] != relay
                for u in donors:
                    challenge(r["launchMeters"][str(u)], u, 1, near, incoming)
                arrival = pages(r["arrival"])
                departure = pages(r["departure"])
                t = contacts(arrival, near, incoming)
                out = contacts(departure, near, incoming)
                before, hands = fund_and_hand(t, donors, panel)
                assert before == Counter({hub: k})
                senders = [incoming[hub][(w & 7) - 3] for w in arrival[hub]]
                predicted = (
                    [relay]
                    if controls_run
                    else [v for v in incoming[hub] if v in donors]
                )
                assert senders == predicted and len(t) == k + int(controls_run)
                cold_credit = sum((w & 7) >= 3 for w in cold[hub])
                actual_tasks = challenge(r["meter"], hub, k, near, incoming)
                expected_payees = [near[hub][(doors[hub] + j) % 3] for j in range(k)]
                assert [u for _, u in actual_tasks] == expected_payees
                assert actual_tasks == [(u, v) for u, v, _ in out]
                assert [near[hub][w & 7] for w in departure[hub]] == expected_payees
                after, after_hands = fund_and_hand(t + out, donors, panel)
                assert after == Counter(expected_payees) and hands == after_hands
                assert set(map(int, r["exitMeters"])) == set(expected_payees)
                for u in expected_payees:
                    challenge(r["exitMeters"][str(u)], u, 1, near, incoming)
                if controls_run:
                    origin = donors[0]
                    assert (
                        hands[origin] == (panel[origin] ^ 63)
                        and hands[origin].bit_count() == 2
                    )
                    assert not any(x for u, x in enumerate(hands) if u != origin)
                    # Compare the hub's entire received word and the paid task (including payload).
                    counts["equalHubBooks"] += int(
                        at_hub[relay] == (arrival[hub], departure[hub], r["meter"])
                    )
                else:
                    assert not any(hands)
                    if k == 1:
                        at_hub[donors[0]] = (arrival[hub], departure[hub], r["meter"])
                        counts["differentExit"] += int(donors[0] != expected_payees[0])
                    else:
                        counts["twoDistinctExits"] += int(
                            len(set(expected_payees)) == 2
                        )
                rest = contacts(pages(r["rest"]), near, incoming)
                final_stock, final_hand = fund_and_hand(t + out + rest, donors, panel)
                assert not final_stock
                # All routes have cleared. The six recorded hand changes retain the source parity.
                final = initial = 0
                for change in final_hand:
                    final ^= change
                for u in donors:
                    initial ^= panel[u]
                assert initial == final
                key = "outside" if controls_run else "double" if k == 2 else "single"
                if (
                    block == "held"
                    and not reverse
                    and (key != "single" or expected_payees != donors)
                ):
                    examples.setdefault(
                        key,
                        dict(
                            seed=seed,
                            hub=hub,
                            donors=donors,
                            relay=relay,
                            firstCredit=cold_credit + 1,
                            lastCredit=cold_credit + k,
                            payers=senders,
                            arrivalTasks=k,
                            payees=expected_payees,
                            launchPanel=initial,
                            residue={u: q for u, q in enumerate(hands) if q},
                        ),
                    )
    assert all(
        v["twoDistinctExits"] == v["pairs"]
        and v["external"] > 0
        and v["equalHubBooks"] == v["external"]
        and v["differentExit"] > 0
        for v in totals.values()
    )
    return json.loads(
        json.dumps(dict(geometry=geometry, counts=totals, examples=examples))
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    a = ap.parse_args()
    result = run()
    path = HERE / "readings.json"
    if a.record:
        path.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(path.read_bytes())
    print(json.dumps({k: result[k] for k in ("counts", "examples")}, indent=2))
