"""Select two routes into one receiver from measured first payments."""

from itertools import combinations, product


def candidates(chart, probes):
    """The chart lists active neighbours by outgoing door, with a drain sentinel."""
    targets = {}
    for h in chart:
        shot = probes[str(h)]
        issue, = bytes.fromhex(shot[str(h)])
        assert issue in (0, 1, 2)
        targets[h] = chart[h][issue]
    for c, doors in sorted(chart.items()):
        if not set(doors) <= chart.keys():
            continue
        for a, b in combinations(sorted(h for h in doors if targets[h] == c), 2):
            f, = set(doors) - {a, b}
            if not set(chart[f]) <= chart.keys():
                continue
            left = sorted(u for u in chart[a] if targets.get(u) == a and b not in chart[u])
            right = sorted(v for v in chart[b] if targets.get(v) == b and a not in chart[v])
            watch = sorted(w for w in chart[f] if not {a, b}.intersection(chart[w]))
            for u, v, w in product(left, right, watch):
                sites = {a, b, c, f, u, v, w}
                if len(sites) != 7:
                    continue
                outside = set(chart) - sites - set().union(*(chart[h] for h in sites))
                if len(outside) >= 2:
                    yield c, a, b, f, u, v, w, *sorted(outside)[:2]
                    break
