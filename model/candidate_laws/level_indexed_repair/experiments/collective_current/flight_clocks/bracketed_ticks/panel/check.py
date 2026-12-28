"""Find and verify the smallest ticket-order proof of Ada's two interval counts."""

import argparse
from collections import Counter, defaultdict
from graphlib import TopologicalSorter
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import witness


def reachable(graph, start):
    visited = {start}
    frontier = [start]
    while frontier:
        for event in graph.get(frontier.pop(), ()):
            if event not in visited:
                visited.add(event)
                frontier.append(event)
    return visited


def minimal(rosters):
    """A smaller subset at the same event can use any continuation of a larger one."""
    kept = []
    for mask in sorted(set(rosters), key=lambda m: (m.bit_count(), m)):
        if all(mask & other != other for other in kept):
            kept.append(mask)
    return kept


def path_rosters(parents, children, start, end):
    region = reachable(children, start) & reachable(parents, end)
    assert start in region and end in region
    dependencies = {e: [p for p in parents[e] if p in region] for e in region}
    paths = {start: [1 << start[0]]}
    for event in TopologicalSorter(dependencies).static_order():
        if event != start:
            station = 1 << event[0]
            paths[event] = minimal(
                mask | station for p in dependencies[event] for mask in paths[p]
            )
    return paths[end]


def stations(mask):
    return [site for site in range(mask.bit_length()) if mask & (1 << site)]


def panel_order(books):
    """Read only the enrolled journals. Ignore all unmatched outside tickets."""
    parents = {}
    issued, received = {}, {}
    for name, book in books.items():
        site = int(name)
        sent = book["sent"].copy()
        seen = Counter()
        first_entry = book["credit"] + book["debit"] + 1
        for entry, word in enumerate(bytes.fromhex(book["words"]), first_entry):
            event = (site, entry)
            parents[event] = [] if entry == first_entry else [(site, entry - 1)]
            slot = word & 7
            if slot < 3:
                sent[slot] += 1
                if str(book["near"][slot]) in books:
                    issued[site, slot, sent[slot]] = (event, word >> 3)
            else:
                payer = book["priority"][slot - 3]
                if str(payer) in books:
                    side = books[str(payer)]["near"].index(site)
                    seen[payer, side] += 1
                    ordinal = books[str(payer)]["sent"][side] + seen[payer, side]
                    received[payer, side, ordinal] = (event, word >> 3)
    assert issued.keys() == received.keys()
    for ticket, (at_payee, payload) in received.items():
        at_payer, sent_payload = issued[ticket]
        assert payload == sent_payload
        parents[at_payee].append(at_payer)
    return parents


def run():
    archive = HERE.parents[3] / "flight_detection/books.json.gz"
    books = witness.read(archive)["arms"]["reference-51"]["local"]
    issues, receipts, parents, credits, _, tickets = witness.decode(books)
    target = [receipts[51, 2, ordinal] for ordinal in (582, 583, 584)]
    ticks = sorted(e for e in receipts.values() if e[0] == 0)
    assert [credits[e] for e in target] == [1744, 1747, 1750]
    assert [credits[e] for e in ticks] == [1954, 1955, 1956]
    children = defaultdict(list)
    for event, earlier in parents.items():
        for p in earlier:
            children[p].append(event)
    boundaries = [(target[1], ticks[0]), (ticks[-1], target[2])]
    first, last = [path_rosters(parents, children, a, b) for a, b in boundaries]
    assert (len(first), len(last)) == (2, 4)
    assert all(34 in stations(mask) for mask in first)

    # Enrollment can require the issuer's copy of each return and of Ada's receipts.
    base = minimal(left | right for left in first for right in last)
    both = minimal(mask | (1 << 51) for mask in base)
    tick_payers = {tickets[t][0] for t in ticks}
    assert tick_payers == {3, 5, 7}
    all_tickets = minimal(mask | sum(1 << u for u in tick_payers) for mask in both)
    smallest = {}
    for name, choices, size in (
        ("receiverClocks", base, 18),
        ("bilateralReturns", both, 19),
        ("bilateralReturnsAndTicks", all_tickets, 21),
    ):
        [selected] = [mask for mask in choices if mask.bit_count() == size]
        assert choices[0].bit_count() == size
        smallest[name] = stations(selected)

    all_sites = {int(name) for name in books}
    counts = {}
    certificate = []
    for name, roster in {
        **smallest,
        "fourObservers": [0, 34, 51, 72],
        "everybodyExcept34": all_sites - {34},
    }.items():
        panel = {str(site): books[str(site)] for site in roster}
        order = panel_order(panel)
        # "positions" independently tries all placements of the three returns among
        # Ada's three ticks, testing each augmented finite order for cycles.
        counts[name] = witness.positions(order, target, ticks)
        if name == "bilateralReturns":
            for a, b in boundaries:
                route = witness.path(order, a, b)
                assert route
                steps = []
                for left, right in zip(route, route[1:]):
                    if left[0] != right[0]:
                        ticket = tickets[right]
                        assert issues[ticket] == left and receipts[ticket] == right
                        steps.append(dict(ticket=ticket, issue=left, receipt=right))
                certificate.append(dict(start=a, end=b, paidSteps=steps))
    all_pairs = [(i, j) for i in range(4) for j in range(4 - i)]
    for name in smallest:
        assert counts[name] == [(0, 3)]
    for name in ("fourObservers", "everybodyExcept34"):
        assert counts[name] == all_pairs
    return dict(minimumRosters=smallest, clockIntervals=counts,
                causalPathsOn19Journals=certificate)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    data = run()
    target = HERE / "certificate.json"
    encoded = json.dumps(data, indent=2) + "\n"
    if args.record:
        target.write_text(encoded)
    assert target.read_text() == encoded
    print("Minimum clock, paired-return and fully paired panels have 18, 19 and 21 journals.")
    print("All three certify (0,3). The four-observer and missing-34 controls allow all ten pairs.")
