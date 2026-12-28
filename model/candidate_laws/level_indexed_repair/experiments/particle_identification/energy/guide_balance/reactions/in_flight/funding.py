"""Which funding assignments can account for receiver 1841's first two receipts?"""

from collections import defaultdict
from graphlib import TopologicalSorter


def assignments(graph, deposits, receiver=1841):
    parents, issues, receipts, _ = graph
    # Only the two receipts at the vacancy are required. Every other station
    # starts with one retained unit. An issue can use any excess available at
    # that local event. A ticket in transit keeps the chosen excess until its
    # matching receipt. The donor names below label grants in possible accounts.
    want = (receiver, 2)
    assert (receiver, 1) in parents[want]
    relevant = {want}
    todo = [want]
    while todo:
        earlier = set(parents[todo.pop()]) - relevant
        relevant.update(earlier)
        todo.extend(earlier)
    outgoing = {event: ticket for ticket, (event, _) in issues.items()}
    incoming = {event: ticket for ticket, (event, _) in receipts.items()}
    incoming_events = set(incoming)
    assert (receiver, 1) in incoming_events and want in incoming_events
    funds = sorted(deposits)
    admit = defaultdict(list)
    for token, u in enumerate(funds):
        admit[u, deposits[u]].append(token)
    transit = {ticket: -k for k, ticket in enumerate(issues, start=3)}
    # Values are a station, a unique negative in-transit ID, 0 for an
    # unadmitted grant, or -1/-2 for the two terminal receipts.
    states = {tuple(u if deposits[u] == 0 else 0 for u in funds)}
    for event in TopologicalSorter(
        {e: parents[e] for e in sorted(relevant)}
    ).static_order():
        u, n = event
        states_after = set()
        for state in states:
            if event in outgoing:
                before, after = u, transit[outgoing[event]]
            else:
                before = transit[incoming[event]]
                after = -n if u == receiver else u
            for token, position in enumerate(state):
                if position != before:
                    continue
                changed = list(state)
                changed[token] = after
                for fresh in admit[event]:
                    assert changed[fresh] == 0
                    changed[fresh] = u
                states_after.add(tuple(changed))
        assert states_after, (event, funds)
        states = states_after
    return sorted({(funds[s.index(-1)], funds[s.index(-2)]) for s in states})
