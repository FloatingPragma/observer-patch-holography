"""Check that every possible simple writing admits the two guided probes."""

from collections import Counter
from itertools import permutations

from . import paths, survey


def collect():
    count = Counter()
    for u, v in permutations(range(20), 2):
        for path, _ in paths.routes(u, v):
            park = survey.parking(path)
            occupied = {h for h, _ in park}
            assert len(occupied) == 2 and {u, v}.isdisjoint(occupied)
            for i, j in zip(path, path[1:]):
                assert i not in occupied and j not in occupied
                for h, s in park:
                    if s == i:
                        assert h in paths.graph()[s] and h in occupied
                        occupied.remove(h)
                        occupied.add(s)
            for h, s in park:
                if s is not None:
                    assert s in occupied and h not in occupied
                    occupied.remove(s)
                    occupied.add(h)
            assert occupied == {h for h, _ in park}
            count[sum(s is not None for _, s in park)] += 1
    assert sum(count.values()) == 250740
    longest = 0
    for x, y in permutations(range(20), 2):
        if y in paths.graph()[x]:
            continue
        tour = survey.tour(x, y)
        assert len(tour) == 60
        depth = 0
        visited = set()
        for i, j, test in tour:
            depth += 1 if test else -1
            assert depth >= 0
            longest = max(longest, depth)
            if test:
                visited.add(tuple(sorted((i, j))))
        assert depth == 0 and visited == set(paths.edges())
    assert longest <= 6
    return dict(count), longest


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print(collect())
