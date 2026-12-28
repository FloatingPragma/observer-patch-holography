"""Reconstruct two-clock order intervals using only local books and paid ticket matches."""

import argparse
import gzip
from collections import deque
from fractions import Fraction
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[1] / "cut_variance"
MATERIAL = CUT / "entropy_volume/material_probe"
sys.path.insert(0, str(MATERIAL))
from read_probe import MASKS, after_source, book, load  # noqa: E402


def reachable(start, edges):
    seen = {start}
    todo = [start]
    while todo:
        for node in edges[todo.pop()]:
            if node not in seen:
                seen.add(node)
                todo.append(node)
    return seen


def graph(size, edges):
    forward, back = [[] for _ in range(size)], [[] for _ in range(size)]
    for a, b in edges:
        forward[a].append(b)
        back[b].append(a)
    pending = [len(row) for row in back]
    queue = deque(i for i, d in enumerate(pending) if d == 0)
    visited = 0
    while queue:
        visited += 1
        for j in forward[queue.popleft()]:
            pending[j] -= 1
            if pending[j] == 0:
                queue.append(j)
    return forward, back, visited == size


def incidence(state, words):
    records = []
    order = []
    issued, received = {}, {}
    for h, history in words.items():
        row = state[h]
        credit = row["credit"]
        entry = credit + row["debit"]
        next_ordinal = {}
        for i, w in enumerate(history):
            entry += 1
            op = w & 7
            if op < 3:
                origin, side = h, op
                table = issued
            else:
                credit += 1
                origin = row["priority"][op - 3]
                side = state[origin]["near"].index(h)
                table = received
            ordinal = next_ordinal.get((origin, side), state[origin]["sent"][side]) + 1
            next_ordinal[origin, side] = ordinal
            ticket = (origin, side, ordinal)
            n = len(records)
            assert ticket not in table
            table[ticket] = n
            records.append((h, entry, credit, op, ticket, w >> 3))
            if i:
                order.append((n - 1, n))
    for t, i in received.items():
        assert t in issued
        uid, side, _ = t
        assert state[uid]["near"][side] == records[i][0]
        assert records[issued[t]][5] == records[i][5]
    for t in issued.keys() - received.keys():
        uid, side, _ = t
        assert state[uid]["near"][side] not in state
    tickets = list(issued)
    index = {t: i for i, t in enumerate(tickets)}
    wire_edges = [(issued[t], n) for t, n in received.items()]
    projected = {(index[records[a][4]], index[records[b][4]]) for a, b in order}
    action = graph(len(records), order + wire_edges)
    assert action[2]
    quotient = graph(len(tickets), projected)
    return records, tickets, index, issued, received, action, quotient


def interval(start, stop, dag):
    f, b, _ = dag
    members = reachable(start, f) & reachable(stop, b)
    assert {start, stop} <= members
    return members


def arm(state, words):
    records, tickets, index, issued, received, action, quotient = incidence(
        state, words
    )
    pulses = sorted(t for t in issued if t[:2] == (45, 0))
    assert all(records[received[t]][0] == 66 for t in pulses)
    output = {}
    for rank in (7, 8):
        a, b = pulses[rank - 1 : rank + 1]
        ai, bi = issued[a], received[b]
        actions = interval(ai, bi, action)
        present_tickets = {records[i][4] for i in actions}
        double = [
            t
            for t in present_tickets
            if issued[t] in actions and received.get(t) in actions
        ]
        q = interval(index[a], index[b], quotient)
        contents = sorted(tickets[i] for i in q)
        assert all(t in received for t in contents)
        assert present_tickets <= set(contents)
        output[str(rank)] = dict(
            startTicket=a,
            endTicket=b,
            emitterCredits=[records[issued[t]][2] for t in (a, b)],
            receiverCredits=[records[received[t]][2] for t in (a, b)],
            actions=[
                [
                    records[n][0],
                    records[n][1],
                    list(records[n][4]),
                    "issue" if records[n][3] < 3 else "receive",
                ]
                for n in sorted(actions, key=lambda n: records[n][:2])
            ],
            completeTickets=sorted(double),
            actionHomes=sorted({records[i][0] for i in actions}),
            touchedTicketCount=len(present_tickets),
            identifiedTicketCount=len(q),
            identifiedTickets=contents,
            identifiedHomes=sorted(
                {
                    records[n][0]
                    for t in contents
                    for n in [issued[t], received.get(t)]
                    if n is not None
                }
            ),
        )
    return dict(
        identifiedGraphAcyclic=quotient[2],
        matchedTickets=len(received),
        unpairedCollectorIssues=len(tickets) - len(received),
        intervals=output,
    )


def run():
    pending = {}
    marked = load(MATERIAL / "tagged-paired.json.gz")
    for seed in (1500, 1501):
        parent = CUT if seed == 1500 else CUT / "nested_sources"
        raw = load(parent / f"books-202-{seed}.json.gz")
        sites = {int(h): s for h, s in raw["sites"].items()}
        probes = load(MATERIAL / f"paired-{seed}.json.gz")
        for m in MASKS:
            initial = raw["modes"]["location"]["runs"][str(m)]["words"]
            st = after_source(sites, book(initial))
            words = book(probes[str(m)]["11+10"])
            if seed == 1500:
                for tag in marked.values():
                    observed = book(tag[str(m)]["words"])
                    assert observed.keys() == words.keys()
                    assert all(
                        bytes(v & 7 for v in observed[h]) == bytes(v & 7 for v in w)
                        for h, w in words.items()
                    )
            result = arm(st, words)
            assert result["identifiedGraphAcyclic"]
            print(
                seed,
                m,
                [
                    (
                        len(q["actions"]),
                        q["identifiedTicketCount"],
                        len(q["identifiedHomes"]),
                    )
                    for q in result["intervals"].values()
                ],
                flush=True,
            )
            pending[f"{seed}/{m}"] = result

    def region(seed, m, rank):
        return pending[f"{seed}/{m}"]["intervals"][str(rank)]

    for rank, totals in [(7, (384, 190, 194)), (8, (682, 339, 343))]:
        item = region(1500, 11, rank)
        assert (
            len(item["actions"]),
            len(item["completeTickets"]),
            item["identifiedTicketCount"],
        ) == totals
    left = set(region(1500, 2, 7)["identifiedTickets"])
    right = set(region(1500, 14, 7)["identifiedTickets"])
    assert (len(left), len(right), len(left & right)) == (163, 163, 132)
    assert (
        region(1501, 10, 8)["identifiedTickets"]
        == region(1501, 11, 8)["identifiedTickets"]
    )
    for setting in (14, 15):
        item = region(1501, setting, 7)
        touched = {tuple(a[2]) for a in item["actions"]}
        assert set(item["identifiedTickets"]) - touched == {(51, 2, 584)}
    exposure = {}
    for seed in (1500, 1501):
        exposure[str(seed)] = {}
        for rank in (7, 8):
            ns = [region(seed, m, rank)["identifiedTicketCount"] for m in MASKS]
            mean = Fraction(sum(ns), len(ns))
            slope = Fraction(
                sum(n * (-1) ** (m & 13).bit_count() for m, n in zip(MASKS, ns)),
                len(ns),
            )
            exposure[str(seed)][str(rank)] = {"mean": str(mean), "slope": str(slope)}
    assert exposure["1500"] == {
        "7": {"mean": "401/2", "slope": "-3"},
        "8": {"mean": "4245/8", "slope": "105/8"},
    }
    return {"arms": pending, "ticketCountByParityExposure": exposure}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Run with assertions enabled")
    out = run()
    f = HERE / "intervals.json.gz"
    data = json.dumps(out, separators=(",", ":"), sort_keys=True).encode()
    if args.record:
        f.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert gzip.decompress(f.read_bytes()) == data
