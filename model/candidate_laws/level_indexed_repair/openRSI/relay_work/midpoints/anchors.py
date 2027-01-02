"""A counterexample when measured intervals leave a group total free."""


def free_shift(groups, anchors):
    """Return one movable set of phases, or None if all differences cancel.

    Phases 2k and 2k+1 carry the two directions of group k. Extra vertices
    can name later operations. Intervals connect their two endpoint phases.
    """
    graph = {i: set() for i in range(2*groups)}
    for x, y in anchors:
        graph.setdefault(x, set()).add(y)
        graph.setdefault(y, set()).add(x)
    while graph:
        pending, part = [next(iter(graph))], set()
        while pending:
            u = pending.pop()
            if u not in part:
                part.add(u)
                pending.extend(graph.pop(u))
        hits = [int(i in part) + int(i+1 in part) for i in range(0, 2*groups, 2)]
        if min(hits) != max(hits):
            return part
    return None


def verify(groups):
    # Consecutive issue intervals and consecutive receipt intervals.
    limit = 2*groups-2
    both = [(i, i+2) for i in range(limit)]
    assert free_shift(groups, both) is None
    # Mixed intervals can work too, by exchanging strands at a cut.
    mixed = [(i, i+2+(1 if i % 2 == 0 else -1)) for i in range(limit)]
    assert free_shift(groups, mixed) is None
    for full in (both, mixed):
        for j in range(limit):
            anchors = full[:j] + full[j+1:]
            # Even replacing a retained interval by two observations to
            # one common later event cannot restore the missing comparison.
            a, b = anchors[0]
            tail = 2*groups
            split = [(a, tail), (b, tail), *anchors[1:]]
            for chosen in (anchors, split):
                part = free_shift(groups, chosen)
                assert part is not None
                # One-unit flight. Both assignments respect strict inter-group
                # order including the pause before the later event.
                base = [5*i for i in range(tail+1)]
                moved = [t + int(i in part) for i, t in enumerate(base)]
                assert all(x+1 < y for x, y in zip(moved, moved[1:]))
                assert all(base[y]-base[x] == moved[y]-moved[x] for x, y in chosen)
                gap = [moved[i+2]+moved[i+3]-moved[i]-moved[i+1]
                       for i in range(0, limit, 2)]
                assert any(x != 20 for x in gap)
