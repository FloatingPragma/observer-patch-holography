"""Ordinary grants, with the two sets of listeners kept separate."""

from collections import Counter, deque
import gzip
import json


def book(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def survey(graph, lane, groups):
    active = sorted(u for u in graph if u % 2 == lane)
    passive = set(graph) - set(active)
    assert all(2 <= sum(v in passive for v in graph[u]) <= 3 for u in active)
    assert set(groups) == set(active)
    for u in passive:
        assert len({groups[v] for v in graph[u] if v in groups}) >= 2
    return [{u: 1 if k == g else 3 for u, g in groups.items()}
            for k in sorted(set(groups.values()))]


def whole_menu(graph, lane):
    groups = {}
    for u in sorted(v for v in graph if v % 2 == lane):
        forbidden = set()
        for v in graph[u]:
            if v in graph:
                others = {groups.get(t) for t in graph[v] if t in graph and t != u}
                if len(others) == 1:
                    forbidden.update(others)
        groups[u] = min({0, 1, 2, 3} - forbidden)
    return survey(graph, lane, groups)


def partial_menu(graph, lane):
    # First valid address-ordered assignments, checked against every listener.
    digits = ("000100100110012011102010222122112221",
              "0010000100110000100010101101100010110111010010111")[lane]
    active = sorted(u for u in graph if u % 2 == lane)
    return survey(graph, lane, dict(zip(active, map(int, digits), strict=True)))


def spread(h, n):
    return tuple((n + 2 - (k - h) % 3) // 3 for k in range(3))


def hidden_doors(graph, grants, listeners):
    # Listener row: first issue, total issues, incoming sides before its
    # first issue, total receipts by side. Doors use the listener's own order.
    seen = {u: set() for u in grants}
    for v, (first, count, mask, *ins) in listeners.items():
        assert 0 <= first < 3 and 0 < mask < 8 and count == sum(ins) > 0
        for k, u in enumerate(graph[v]):
            if mask & (1 << k):
                assert u in grants and ins[k] > 0
                seen[u].add(v)
    result = {}
    for u, n in grants.items():
        if n == 3:
            assert seen[u] == set(graph[u]) & listeners.keys()
        else:
            assert n == 1
            if seen[u]:
                (target,) = seen[u]
                result[u] = graph[u].index(target)
            else:
                (result[u],) = [i for i, t in enumerate(graph[u]) if t not in listeners]
    return result


def decode(graph, lane, reports, calibration=None):
    """Infer the doors from one lane's reports, or its signed total on the patch."""
    complete = calibration is None
    own = {u for u in graph if u % 2 == lane}
    other = graph.keys() - own
    menu = (whole_menu(graph, 0) + whole_menu(graph, 1) if complete
            else partial_menu(graph, 1 - lane))
    assert len(menu) == len(reports)
    if not complete:
        q, b = calibration
        total = stale = 0
    turns, received, opening = Counter(), Counter(), {}
    tested = set()
    for i, (grants, words) in enumerate(zip(menu, reports, strict=True)):
        local = dict(zip(sorted(own), words, strict=True))
        if other == grants.keys():
            doors = hidden_doors(graph, grants, local)
            for u, k in doors.items():
                assert u not in tested
                tested.add(u)
                if complete:
                    opening[u] = (k - turns[u]) % 3
                else:
                    # At a zero-weight site the unknown number of outside
                    # arrivals drops out of the signed change.
                    total += b[u][k] - turns[u] * q.get(u, 0) + received[u]
                    stale += b[u][k]
        for u, (h, n, mask, *ins) in local.items():
            assert len(ins) == 3 and min(ins) >= 0 and n == sum(ins) + grants.get(u, 0)
            assert n > 0 and 0 <= h < 3
            if u in grants:
                assert mask == 0
            if not i:
                opening[u] = h
                if not complete:
                    total += b[u][h]
                    stale += b[u][h]
            assert h == (opening[u] + turns[u]) % 3
            turns[u] += n
            for v, sent, got in zip(graph[u], spread(h, n), ins, strict=True):
                if v in other:
                    turns[v] += sent
                    if not complete:
                        received[v] += got * q.get(u, 0)
                elif complete:
                    assert got == 0
        for u in other:
            turns[u] += grants.get(u, 0)
    assert tested == other
    if not complete:
        assert sum(q.values()) % 3 == 0
        return total % 3, stale % 3
    assert opening.keys() == graph.keys()
    return opening, {u: (h + turns[u]) % 3 for u, h in opening.items()}


def predict(graph, doors, grants):
    """Legal batch queue for a held-out release. No half-service timing."""
    left = Counter(grants)
    todo = deque(left)
    amounts = dict.fromkeys(graph, 0)
    while todo:
        u = todo.popleft()
        n = left.pop(u)
        h = (doors[u] + amounts[u]) % 3
        amounts[u] += n
        for v, sent in zip(graph[u], spread(h, n), strict=True):
            if sent and v in graph:
                if v not in left:
                    todo.append(v)
                left[v] += sent
    return {u: spread(doors[u], n) for u, n in amounts.items()}


def challenges(graph):
    yield [0]
    yield [max(graph)]
    yield [0, max(graph)]
    yield sorted(graph)
