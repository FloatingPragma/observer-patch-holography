"""Count-only consequences of the cyclic door rule for every positive integer purchase."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

READ = run_path(str(Path(__file__).with_name("loops.py")))
UNIT = READ["UNIT"]
RINGS = (READ["EIGHT"], READ["TWELVE"])
CUTOFF = 1732


def inverse(sites):
    """Invert the grounded contact matrix over the rationals."""
    rows = []
    for h in range(len(sites)):
        near = sites[h][0]
        assert len(set(near)) == 3
        rows.append([Fraction(3 * (i == h) - (i in near)) for i in range(len(sites))]
                    + [Fraction(i == h) for i in range(len(sites))])
    for h, row in enumerate(rows):
        pivot = row[h]
        assert pivot > 0
        row[:] = [x / pivot for x in row]
        for j, other in enumerate(rows):
            if j != h and other[h]:
                factor = other[h]
                other[:] = [x - factor * y for x, y in zip(other, row)]
    g = [row[len(sites):] for row in rows]
    for i, (near, _, _) in sites.items():
        for j in sites:
            assert 3 * g[i][j] - sum(g[k][j] for k in near if k in sites) == (i == j)
            assert g[i][j] == g[j][i]
    return g


def limits(g, edges):
    return {(u, v): g[u][u] + g[v][v] - 2 * g[u][v] for u, v in edges}


def bounds(sites, g, edges):
    """Support of a difference of two prefixes, allowing any initial door."""
    out = {}
    for u, v in edges:
        z = [row[u] - row[v] for row in g]
        budget = 0
        for near, _, _ in sites.values():
            values = [z[i] if i in sites else 0 for i in near]
            mean = sum(values) / 3
            budget += max(abs(x - mean) for x in values)
        out[u, v] = budget
    return out


def limit_check(sites, edges, parent):
    g = inverse(sites)
    r = limits(g, edges)
    bound = bounds(sites, g, edges)
    assert Counter(r.values()) == {Fraction(1013, 1620): 12, Fraction(229, 360): 6,
                                   Fraction(2101, 3240): 18, Fraction(13, 20): 18}
    assert READ["dominates"](READ["TWELVE"], r)
    result = READ["evaluate"](parent, edges, r)
    assert result == (9, 0, 1925601758)
    print("limit", result)
    return r, bound


def beyond(r, bound, q):
    """Worst signed difference on twelve legs at every dose >= q."""
    ring = READ["TWELVE"]
    gap = 0
    for i, (x, y) in enumerate(zip(ring, ring[1:])):
        e = READ["EDGE"](x, y)
        if i % 2:
            gap += READ["floor_root"](r[e] - bound[e] / q)
        else:
            gap -= READ["floor_root"](r[e] + bound[e] / q) + 1
    return gap // 12


def sequential(sites, ready):
    """Legal count script for the least-action theorem. No dates or marks."""
    d = [[0] * 38 for _ in sites]
    cursor = [list(ready) for _ in sites]
    doors = [sites[h][0] for h in range(38)]
    for q in range(1, CUTOFF):
        for u, row in enumerate(d):
            h = u
            while h < 38:
                row[h] += 1
                k = cursor[u][h]
                cursor[u][h] = (k + 1) % 3
                h = doors[h][k]
            assert h == 40
        yield q, d


def small(sites, ready, edges, r, bound):
    best = (UNIT, 0)
    sample = {}
    ring_edges = {READ["EDGE"](u, v) for ring in RINGS for u, v in zip(ring, ring[1:])}
    for q, d in sequential(sites, ready):
        w = READ["prices"](d, ring_edges, q)
        err = max((abs(READ["disagreement"](p, w)) - len(p) // 2) // (len(p) - 1)
                  for p in RINGS)
        best = min(best, (err, q))
        if q in READ["DOSES"]:
            sample[q] = [row.copy() for row in d]
            full = READ["prices"](d, edges, q)
            assert all(q * abs(full[e] - r[e]) <= bound[e] for e in edges)
    print("two-ring lower bound and dose", best)
    return best, sample


def check():
    data = READ["purchases"]()
    seen = {}
    for case, sites in READ["openings"]():
        parent, edges = READ["FLIGHT"]["survey"](sites)
        chart = [sites[h][0] for h in range(38)]
        if not seen:
            reference = chart
            r, bound = limit_check(sites, edges, parent)
            large = beyond(r, bound, CUTOFF)
            print("large-dose lower bound", large)
            assert large > 963_000_000
        assert chart == reference
        ready = tuple(READ["next_slots"](sites))
        if ready not in seen:
            seen[ready] = small(sites, ready, edges, r, bound)
        best, sample = seen[ready]
        assert best[0] > 390_000_000
        for q in READ["DOSES"]:
            assert READ["counts"](sites, data[case, q], q) == sample[q]
    assert len(seen) == 3


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
