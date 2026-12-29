"""Upper bound on the difference in stale clock marks that can reach a reader."""

from heapq import heappop, heappush


def paths_to(reader, predecessors, marks):
    # Minimum, over directed paths to this reader, of the largest old mark
    # already present anywhere on the path. Include both endpoints.
    initial = marks[reader]
    ceiling = {reader: initial}
    toward = {}
    queue = [(initial, reader)]
    while queue:
        bound, home = heappop(queue)
        if ceiling[home] != bound:
            continue
        for peer in predecessors[home]:
            candidate = max(bound, marks[peer])
            if peer not in ceiling or candidate < ceiling[peer]:
                ceiling[peer] = candidate
                toward[peer] = home
                heappush(queue, (candidate, peer))
    return ceiling, toward
