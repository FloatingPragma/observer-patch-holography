"""What can be predicted with the fifth source muted? No input carries any mark."""

from bisect import bisect_right
from collections import defaultdict, deque


def project(sites):
    """Retain physical contacts and local order. Match payments by ordinal."""
    outgoing = defaultdict(list)
    incoming = defaultdict(list)
    for h, (near, priority, text) in sites.items():
        credit = 0
        for position, word in enumerate(bytes.fromhex(text), 1):
            assert word < 6
            if word < 3:
                outgoing[h, near[word]].append(position)
            else:
                credit += 1
                incoming[priority[word - 3], h].append((position, credit))
    links = defaultdict(list)
    for (u, v), offers in outgoing.items():
        if v in sites:
            arrivals = incoming[u, v]
            m = min(len(offers), len(arrivals))
            links[u].append((v, offers[:m], arrivals[:m]))
    return links


def forecast(sites, source):
    links = project(sites)
    distance = {source: 0}
    todo = deque([source])
    while todo:
        h = todo.popleft()
        for v in sites[h][0]:
            if v in sites and v not in distance:
                distance[v] = distance[h] + 1
                todo.append(v)

    # The first eligible issue through a door arrives earlier in the
    # receiving book than all later issues through that same door.
    first = {source: (0, 0)}
    todo.append(source)
    while todo:
        h = todo.popleft()
        for v, offers, arrivals in links[h]:
            i = bisect_right(offers, first[h][0])
            if i < len(offers) and (v not in first or arrivals[i] < first[v]):
                first[v] = arrivals[i]
                todo.append(v)
    return distance, {h: credit for h, (_, credit) in first.items()}
