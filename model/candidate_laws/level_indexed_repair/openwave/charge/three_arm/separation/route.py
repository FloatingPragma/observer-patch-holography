"""Select a common inlet using only the physical chart and occupied catchers."""

from collections import deque


def paths(chart, stops, workers, drains):
    def tree(root, barred):
        toward = {root: None}
        queue = deque([root])
        while queue:
            u = queue.popleft()
            for v in sorted(chart[u]):
                if v in chart and v not in barred and v not in toward and not drains(v):
                    toward[v] = u
                    if v not in stops:
                        queue.append(v)
        return toward

    # Shortest common lead on the enrolled collar. The terminal has never
    # participated in the science release. A stop cannot relay another stop.
    candidates = []
    for detector in sorted(set(chart) - workers - set(stops)):
        if drains(detector) or any(drains(u) for u in chart[detector]):
            continue
        for join in chart[detector]:
            if join not in chart or join in stops or drains(join):
                continue
            toward = tree(join, {detector})
            if not all(s in toward for s in stops):
                continue
            routes = []
            for stop in stops:
                route = [stop]
                while route[-1] != join:
                    route.append(toward[route[-1]])
                routes.append(route + [detector])
            sizes = [len(line) for line in routes]
            candidates.append(((max(sizes), sum(sizes), detector, join), routes))
    return min(candidates)[1]
