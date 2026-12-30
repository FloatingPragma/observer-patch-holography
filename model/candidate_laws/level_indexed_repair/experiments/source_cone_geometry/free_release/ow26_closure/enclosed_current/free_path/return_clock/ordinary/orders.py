"""Define separated purchases using the chart and the first-door survey."""

from itertools import product


def remote_pair(chart, targets, protected):
    excluded = set(protected)
    for h in protected:
        excluded.update(chart[h])
    eligible = sorted(h for h, v in targets.items()
                      if h not in excluded and v in chart and v not in excluded)
    # Both register lanes are public in this chart. Verify the bipartition
    # independently in the reader before using addresses to select payers.
    c = protected[0]
    for r in eligible:
        if (r-c) % 2:
            continue
        for s in eligible:
            if (s-c) % 2 and len({r, s, targets[r], targets[s]}) == 4:
                return r, s
    return ()


def preparations(chart, targets, sites):
    c, a, b, f, u, v, w, x, y = sites
    pair = remote_pair(chart, targets, sites)
    if pair:
        for i, j in product((0, 1), repeat=2):
            funds = {u: 1+i, v: 1+j}
            if not i:
                funds[x] = 1
            if not j:
                funds[y] = 1
            yield f"{i}{j}", funds, pair
    neighbours = set(chart[u]+chart[v])
    if (len(neighbours) != 6 or not neighbours <= chart.keys()
            or neighbours.intersection(sites[:7]) != {a, b}):
        return
    pair = remote_pair(chart, targets, sites[:7]+tuple(sorted(neighbours)))
    if pair:
        yield "direct", dict.fromkeys(neighbours | {u, v}, 1), pair
        yield "single", {u: 2, v: 2} | dict.fromkeys(neighbours-{a, b}, 1), pair
        yield "turn", {u: 4, v: 4}, pair
