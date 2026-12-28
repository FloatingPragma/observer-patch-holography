"""Check which 1+1 exclusions depend on preserving absent paid paths."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import heapq
from itertools import combinations, pairwise, permutations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
TIME_STEP = 100


def endpoints(arm):
    """Re-read the two distinct ends of the payment using owners and absolute entries."""
    parents, credit, tickets, stations = {}, {}, defaultdict(dict), {}
    for key, book in arm["books"].items():
        owner = int(key)
        sent, received = list(book["sent"]), Counter()
        now = book["credit"]
        previous = None
        opening = now + book["debit"]
        stations[owner] = []
        for entry, word in enumerate(bytes.fromhex(book["words"]), opening + 1):
            op = word & 7
            at = (owner, entry)
            parents[at] = {previous} if previous else set()
            previous = at
            if op < 3:
                sent[op] += 1
                ticket, role = (owner, op, sent[op]), "issue"
            else:
                assert op <= 5
                now += 1
                source = book["priority"][op - 3]
                source_book = arm["books"][str(source)]
                side = source_book["near"].index(owner)
                received[source, side] += 1
                ticket = (
                    source,
                    side,
                    source_book["sent"][side] + received[source, side],
                )
                role = "receipt"
            assert role not in tickets[ticket]
            tickets[ticket][role] = (at, word >> 3)
            credit[at] = now
            stations[owner].append(at)
    for (source, side, _), roles in tickets.items():
        issue, labels = roles["issue"]
        destination = arm["books"][str(source)]["near"][side]
        if destination == arm["sink"]:
            assert set(roles) == {"issue"}
        else:
            receipt, received_labels = roles["receipt"]
            assert (
                labels == received_labels
                and issue != receipt
                and receipt[0] == destination
            )
            parents[receipt].add(issue)
    return parents, tickets, credit, stations


def past_sets(parents):
    # Lexicographic ready-queue tie breaking defines reproducible alternative coordinates.
    waiting = {e: len(ps) for e, ps in parents.items()}
    successors = defaultdict(list)
    for e, ps in parents.items():
        for p in ps:
            successors[p].append(e)
    ready = [e for e, n in waiting.items() if not n]
    heapq.heapify(ready)
    past = {}
    while ready:
        e = heapq.heappop(ready)
        past[e] = set(parents[e]).union(*(past[p] for p in parents[e]))
        for f in successors[e]:
            waiting[f] -= 1
            if not waiting[f]:
                heapq.heappush(ready, f)
    assert len(past) == len(parents)
    return past


def witness_order(events, past):
    return {
        (i, j)
        for i, a in enumerate(events)
        for j, b in enumerate(events)
        if a in past[b]
    }


def minimum_extension(n, required):
    # Ranks in two linear extensions are the two strictly ordered null coordinates.
    # Enumerating all pairs also checks the minimum over all such charts.
    orders = []
    for order in permutations(range(n)):
        rank = {u: i for i, u in enumerate(order)}
        if all(rank[u] < rank[v] for u, v in required):
            relation = {(u, v) for u, v in combinations(order, 2)}
            orders.append((order, relation))
    value = None
    for index, (first, left) in enumerate(orders):
        for second, right in orders[index:]:
            extra = sorted((left & right) - required)
            item = (len(extra), extra, first, second)
            if value is None or item < value:
                value = item
    amount, extra, first, second = value
    return dict(
        linearExtensions=len(orders),
        minimumExtra=amount,
        extraComparisons=extra,
        firstNullOrder=first,
        secondNullOrder=second,
    )


def permissive_chart(past, stations, receiving):
    # Each event has its own time. Different observers stay in disjoint spatial
    # strips even when their proper times are interpolated between credits.
    ranks = {e: i for i, e in enumerate(past)}
    ordered = list(ranks)
    additions = 0
    minimum = None
    for a, b in combinations(ordered, 2):
        dt = TIME_STEP * (ranks[b] - ranks[a])
        dx = b[0] - a[0]
        gap = dt * dt - dx * dx
        assert dt > 0 and gap > 0 and b not in past[a]
        minimum = gap if minimum is None else min(gap, minimum)
        additions += a not in past[b]

    intervals = 0
    for track in stations.values():
        if not track:
            continue
        # Allocate one proper-time unit between consecutive receipts of the
        # same observer. The open tails are free and all segments are positive.
        hits = [i for i, e in enumerate(track) if e in receiving]
        tau = [Fraction(1, len(track) + 1)] * (len(track) - 1)
        for i, j in pairwise(hits):
            tau[i:j] = [Fraction(1, j - i)] * (j - i)
            assert sum(tau[i:j]) == 1
            intervals += 1
        for i, (a, b) in enumerate(pairwise(track)):
            dt = TIME_STEP * (ranks[b] - ranks[a])
            span = tau[i]
            turns = 2 * dt
            assert 0 < span < dt
            # K triangular out-and-back excursions have displacement
            # sqrt(dt^2 - span^2)/(2K) and total proper time exactly span.
            assert 4 * (dt * dt - span * span) < turns * turns
    return dict(
        events=len(past),
        strictTimelikePairs=len(past) * (len(past) - 1) // 2,
        additionalCausalPairs=additions,
        minimumIntervalSquared=minimum,
        wholeReceiptIntervals=intervals,
        rankOrder=[list(e) for e in ordered],
    )


def run():
    arms = json.loads(gzip.decompress((HERE / "triple-records.json.gz").read_bytes()))
    proofs = json.loads((HERE / "triple-obstructions.json").read_text())
    rows = []
    for arm, proof in zip(arms, proofs, strict=True):
        assert arm["seed"] == proof["seed"] and arm["plan"] == proof["plan"] == [
            1,
            1,
            1,
        ]
        parents, tickets, credit, stations = endpoints(arm)
        past = past_sets(parents)
        witness = proof["certificate"]
        events = []
        for site, cr, entry, source, side, ordinal in witness["receipts"]:
            r = tickets[source, side, ordinal]["receipt"][0]
            assert r == (site, entry) and credit[r] == cr
            events.append(r)
        assert len(set(events)) == len(events)
        order = witness_order(events, past)
        assert order == set(map(tuple, witness["precedes"]))
        rival = minimum_extension(len(events), order)
        assert rival["minimumExtra"] == 1
        # A different model *identifies* the sending and receiving records
        # of a ticket. Test the original witness on that quotient as well.
        home = {e: t for t, roles in tickets.items() for e, _ in roles.values()}
        merged = {t: set() for t in tickets}
        for e, ps in parents.items():
            merged[home[e]].update(home[p] for p in ps if home[p] != home[e])
        merged_past = past_sets(merged)
        merged_witness = [home[e] for e in events]
        assert len(set(merged_witness)) == len(events)
        merged_order = witness_order(merged_witness, merged_past)
        assert order <= merged_order
        merged_result = minimum_extension(len(events), merged_order)

        receiving = {
            roles["receipt"][0] for roles in tickets.values() if "receipt" in roles
        }
        chart = permissive_chart(past, stations, receiving)
        rows.append(
            dict(
                seed=arm["seed"],
                witnessEvents=events,
                witnessOnly=rival,
                ifTicketEndsIdentified=dict(
                    totalEvents=len(merged),
                    additionalWitnessComparisons=sorted(merged_order - order),
                    witnessOnly=merged_result,
                ),
                wholeChart=chart,
            )
        )
    return dict(
        convention="One paid endpoint per (station, absolute entry). In the full permissive flat (t,x) chart x equals station and t equals 100 times its zero-based rank in rankOrder. Unpaid causal opportunities are allowed. Uniform proper time per receipt is a supplied calibration.",
        trials=rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    result = run()
    path = HERE / "hidden-paths.json"
    raw = json.dumps(result, separators=(",", ":"), ensure_ascii=False) + "\n"
    if args.record:
        path.write_text(raw)
    assert json.loads(path.read_bytes()) == json.loads(raw)
    for row in result["trials"]:
        print(
            row["seed"],
            row["witnessOnly"],
            row["ifTicketEndsIdentified"],
            row["wholeChart"]["additionalCausalPairs"],
        )
