"""Check the branch-order formula against actual identity on every admissible pair move."""
from collections import deque
from itertools import combinations, product


def check(lengths):
    center = (-1, 0)
    neighbours = {center: []}
    for branch, length in enumerate(lengths):
        previous = center
        for depth in range(1, length + 1):
            site = (branch, depth)
            neighbours.setdefault(site, []).append(previous)
            neighbours[previous].append(site)
            previous = site
    visited = 0
    for start in combinations(sorted(set(neighbours) - {center}), 2):
        # The keys include the last incoming arm while one body is at the center.
        queue = deque([(start, None, False)])
        seen = {}
        while queue:
            positions, incoming, flip = queue.popleft()
            key = positions, incoming
            if key in seen:
                assert seen[key] == flip
                continue
            seen[key] = flip
            if incoming is None:
                assert center not in positions
                assert flip == (positions[1] < positions[0])
            for j, u in enumerate(positions):
                other = positions[1-j]
                for v in neighbours[u]:
                    if v == other:
                        continue
                    last, change = incoming, flip
                    if v == center:
                        assert last is None
                        last = u[0]
                    elif u == center:
                        assert last is not None
                        change ^= (last <= other[0]) != (v[0] <= other[0])
                        last = None
                    target = (v,other) if j == 0 else (other,v)
                    queue.append((target,last,change))
        visited += len(seen)
    return visited


if __name__ == "__main__":
    total = sum(check(arms) for arms in product(range(1,4), repeat=3))
    print(f"27 subdivided guides, {total} reachable checks of position and most recent inlet.")
