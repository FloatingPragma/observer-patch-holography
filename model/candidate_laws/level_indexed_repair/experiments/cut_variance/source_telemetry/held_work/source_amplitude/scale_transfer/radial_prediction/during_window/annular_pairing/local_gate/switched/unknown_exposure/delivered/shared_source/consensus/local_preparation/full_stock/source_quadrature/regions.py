"""Choose two connected source surveys before reading their traffic."""

from collections import deque

HOMES = {0, 3, 2, 9, 4, 13, 6, 1}
ROOT = 43


def region(sites, target):
    queue = deque([(2,)])
    seen = HOMES - {target}
    while queue:
        path = queue.popleft()
        if path[-1] == target:
            assert ROOT in path
            return path
        for neighbour in sorted(sites[path[-1]]["near"]):
            if neighbour in sites and neighbour not in seen:
                seen.add(neighbour)
                queue.append((*path, neighbour))
    raise ValueError("The registered source homes lack a permitted path")


def tree(path):
    centre = path.index(ROOT)
    parent = {u: v for u, v in zip(path[:centre], path[1 : centre + 1], strict=True)}
    parent.update(
        {u: v for u, v in zip(path[centre + 1 :], path[centre:-1], strict=True)}
    )
    return parent, [*path[:centre], *reversed(path[centre + 1 :]), ROOT]
