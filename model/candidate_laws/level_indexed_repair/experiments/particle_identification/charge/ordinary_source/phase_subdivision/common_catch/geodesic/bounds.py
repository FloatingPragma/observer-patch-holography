"""Exhaust all admissible one-surplus route prefixes with radius one or two."""

from collections import Counter


def neighbourhood(graph, u, r):
    seen = {u}
    front = {u}
    for _ in range(r):
        front = {v for p in front for v in graph[p] if v in graph} - seen
        seen.update(front)
    return seen


def explore(graph, w0, w1, r):
    # Reducing a common unit on both lanes leaves three relative lane
    # calibrations. The third exchanges the lanes of the second. A path
    # preserving both first and second preserves the entire set.
    balls = {u: neighbourhood(graph, u, r) for u in graph}
    next_door = {}
    trail = {}
    shape = Counter()
    far = Counter()
    longest = Counter()

    def visit(u, n, live, strict):
        nonlocal level, front
        # live has bit 0 for the reference meter and bit 1 for its alternative.
        while n > bound and level < n and u not in distance:
            level += 1
            front = {
                y for x in front for y in graph[x] if y in graph and y not in distance
            }
            distance.update(dict.fromkeys(front, level))
        # A route no longer than the smallest attained maximum cannot
        # improve any distance bound. Otherwise expand the exact BFS.
        d = distance.get(u, 0)
        for m in (1, 2, 3):
            if live & m == m:
                key = m, False
                shape[key] += 1
                if d > far[key]:
                    far[key] = d
                if n > longest[key]:
                    longest[key] = n
            if strict & m == m:
                key = m, True
                shape[key] += 1
                if d > far[key]:
                    far[key] = d
                if n > longest[key]:
                    longest[key] = n
        old = next_door.get(u)
        before = trail.get(u, (0, 0))
        for i in range(3) if old is None else (old,):
            v = graph[u][i]
            if v not in graph:
                continue
            # The changing door u stays in the new ball. Its fresh
            # increment plus the new stock weight equals the old stock
            # weight. Test this cut before changing any records.
            x, y = w0[u] - target, w1[u] - target
            exact = strict
            interior = balls[v]
            for a, (p, q) in trail.items():
                if a in interior:
                    x += p
                    y += q
                elif exact:
                    if p:
                        exact &= ~1
                    if q:
                        exact &= ~2
            good = live
            if x % 9:
                good &= ~1
            if y % 9:
                good &= ~2
            if not good:
                continue
            next_door[u] = (i + 1) % 3
            trail[u] = (
                (before[0] + w0[u] - w0[v]) % 9,
                (before[1] + w1[u] - w1[v]) % 9,
            )
            visit(v, n + 1, good, exact & good)
            if old is None:
                del next_door[u], trail[u]
            else:
                next_door[u] = old
                trail[u] = before

    for origin in graph:
        target = w0[origin]
        if target not in (3, 6):
            continue
        assert w1[origin] == target
        distance = {origin: 0}
        front = {origin}
        level = 0
        bound = min(far[m, t] for m in (1, 2, 3) for t in (True, False))
        visit(origin, 0, 3, 3)
        assert not next_door and not trail
    return {k: (shape[k], longest[k], far[k]) for k in sorted(shape)}
