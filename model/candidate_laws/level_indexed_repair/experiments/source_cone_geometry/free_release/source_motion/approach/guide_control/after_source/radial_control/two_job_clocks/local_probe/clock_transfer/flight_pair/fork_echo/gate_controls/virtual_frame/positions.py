"""Recover an injective equal-edge spatial realization of the paid contact graph."""

from collections import defaultdict, deque


def realize(edges, star):
    near = defaultdict(set)
    for a, b in edges:
        near[a].add(b)
        near[b].add(a)
    y, f, o, p = star
    positions = {y: (0, 0, 0), f: (1, 0, 0), o: (0, 1, 0), p: (0, 0, 1)}
    parity = {y: 0}
    queue = deque([y])
    while queue:
        a = queue.popleft()
        for b in near[a]:
            if b not in parity:
                parity[b] = 1 - parity[a]
                queue.append(b)
            assert parity[a] != parity[b]

    def options(a):
        coords = positions[a]
        sign = 1 if parity[a] == 0 else -1
        return {
            tuple(x + sign * (i == j) for i, x in enumerate(coords)) for j in range(3)
        }

    # Search one component at a time; the relative positions of disjoint
    # components are unmeasured. Keep their displayed vertices distinct.
    def extend():
        free = near.keys() - positions.keys()
        if not free:
            return True
        choices = []
        for b in free:
            used = near[b] & positions.keys()
            if used:
                allowed = set.intersection(*(options(a) for a in used)) - set(
                    positions.values()
                )
                choices.append((len(allowed), -len(used), -len(near[b]), b, allowed))
        if choices:
            _, _, _, b, allowed = min(choices)
        else:
            b = min(free)
            parity[b] = 0
            todo = deque([b])
            while todo:
                v = todo.popleft()
                for u in near[v]:
                    if u not in parity:
                        parity[u] = 1 - parity[v]
                        todo.append(u)
                    assert parity[u] != parity[v]
            allowed = {(10 + max(pos[0] for pos in positions.values()), 0, 0)}
        for pos in sorted(allowed):
            positions[b] = pos
            if extend():
                return True
            del positions[b]
        return False

    assert extend()
    assert len(set(positions.values())) == len(near)
    for a, b in edges:
        assert positions[b] in options(a)
    return positions
