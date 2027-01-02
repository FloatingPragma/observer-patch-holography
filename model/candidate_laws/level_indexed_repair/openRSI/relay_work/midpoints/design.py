"""Two local orderings from one walk through the working contacts."""

from collections import deque


def distances(graph, start):
    distance = {start: 0}
    queue = deque([start])
    while queue:
        u = queue.popleft()
        for v in graph[u]:
            if v not in distance:
                distance[v] = distance[u] + 1
                queue.append(v)
    return distance


def orientation(graph, reverse=False):
    """Orient tree edges down and every remaining edge up."""
    arrows = {u: set() for u in graph}
    seen = set()

    def visit(u, parent):
        seen.add(u)
        for v in sorted(graph[u]):
            if v not in seen:
                arrows[u].add(v)
                visit(v, u)
            elif v != parent and u not in arrows[v]:
                arrows[u].add(v)

    visit(0, None)
    back = {v: set(graph[v]) - arrows[v] for v in graph}
    for adj in (arrows, back):
        assert distances(adj, 0).keys() == graph.keys()
        assert all(u in graph[v] and u not in adj[v] for u in graph for v in adj[u])
    return back if reverse else arrows


def rotation(doors, sink, out):
    options = []
    for start in range(3):
        row = doors[start:] + doors[:start]
        order = [v for v in row if v != sink]
        signs = [v in out for v in order]
        if signs == sorted(signs):
            options.append((row[-1] == sink, start, order))
    _, start, order = min(options)
    return start, order


def target(graph, writers):
    longest = max(max(distances(graph, v).values()) for v in writers)
    return 1 + (longest + 1) // 2


def funding(u, degree, count):
    if u % 2:
        return 1 + count * (3 - degree)
    return 4 + (count - 1) * (3 - degree)
