"""Finite checks for the released 80-home chart. No random tapes or observer counts."""

from collections import Counter, defaultdict
from itertools import combinations

from . import traffic


def unrestricted(edges):
    """Forget the signs. At every meeting allow either rotation independently."""
    fixed = [edges[i-1 if i % 3 else i+2] for i in range(len(edges))]
    other = [edges[i+1 if i % 3 != 2 else i-2] for i in range(len(edges))]
    paths = [(pair,) for pair in combinations(range(len(edges)), 2)]
    for _ in range(11):
        after = []
        for path in paths:
            a, b = path[-1]
            after.append(path+(tuple(sorted((fixed[a], fixed[b]))),))
            if a//3 == b//3:
                after.append(path+(tuple(sorted((other[a], other[b]))),))
        paths = after
    return fixed, paths


def verify_intervals(fixed, paths):
    """A bit at each opening address follows that address under the fixed rotation."""
    source = list(range(len(fixed)))
    bits = []
    for _ in range(12):
        bits.append([1 << x for x in source])
        moved = [0]*len(fixed)
        for i, j in enumerate(fixed):
            moved[j] = source[i]
        source = moved
    all_slots = (1 << len(fixed))-1
    for path in paths:
        ever = ended = 0
        for (x, y), row in zip(path, bits, strict=True):
            vacant = row[x] | row[y]
            occupied = all_slots ^ vacant
            if ended & occupied:
                raise ValueError("An occupied trajectory restarted")
            ended |= ever & vacant
            ever |= occupied


def turns(near, path):
    """Departures from quiet. Neighbours may unanimously depart after the third entry."""
    older = last = set()
    for a, b in path[:-1]:
        singles = {a//3} ^ {b//3}
        keep = {h for h in singles if len(last.intersection(near[h])) in (0, 3)}
        older, last = last, older ^ keep
        yield tuple(sorted(last))


def tables(near, edges):
    fixed, paths = unrestricted(edges)
    verify_intervals(fixed, paths)
    allowed = traffic.catalogue(near, edges)
    groups = defaultdict(list)
    for first, choices in allowed.items():
        for path in choices:
            key = tuple(turns(near, path))
            if key[:3] != first:
                raise ValueError("Inconsistent three-turn signature")
            groups[key].append(path)
    if not {p for rows in groups.values() for p in rows}.issubset(paths):
        raise ValueError("The unrestricted model lost a legal path")
    index = [{} for _ in range(9)]
    for key, choices in groups.items():
        for t in range(2, 11):
            mapping = index[t-2]
            for path in choices:
                pair = path[t-1]
                if mapping.setdefault(key[:t+1], pair) != pair:
                    raise ValueError("Turn prefix does not identify this pair")
    full = [sum(len({path[t] for path in rows}) > 1 for rows in groups.values())
            for t in range(12)]
    return index, dict(unrestricted=len(paths), allowed=sum(map(len, groups.values())),
                       prefixes=list(map(len, index)), ambiguous=full,
                       widths=sorted(Counter(map(len, groups.values())).items()))
