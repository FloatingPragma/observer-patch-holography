"""Find disjoint converging commissioning trees on the actual mounting."""
from collections import defaultdict, deque
from itertools import permutations


def branches(mesh, root, target, keep, count, reverse):
    parents = {root: None}
    levels = defaultdict(list)
    queue = deque([(root, 0)])
    while queue:
        u, depth = queue.popleft()
        levels[depth].append(u)
        if len(levels[depth]) == count:
            paths = []
            for end in levels[depth]:
                path = [end]
                while path[-1] != root:
                    path.append(parents[path[-1]])
                paths.append([*path, target])
            return paths
        for v in sorted(map(int, mesh.near[u]), reverse=reverse):
            if v < mesh.sink and v not in keep and v not in parents:
                parents[v] = u
                queue.append((v, depth + 1))
    return []


def channels(mesh, roots, targets, keep, counts):
    for order in permutations(range(len(roots))):
        for reverse in (False, True):
            blocked = set(keep) | set(roots) | set(targets)
            paths = [None] * len(roots)
            for i in order:
                routes = branches(mesh, roots[i], targets[i], blocked, counts[i], reverse)
                if not routes:
                    break
                paths[i] = routes
                blocked.update(v for row in routes for v in row)
            if all(paths):
                return paths
    raise ValueError("No disjoint commissioning trees on this mounting")
