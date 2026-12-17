"""Joint incoming loads and one held exchange after the v5 opening."""

import json
from collections import Counter
from functools import cache
from itertools import combinations
from math import prod
from pathlib import Path

from ... import dynamics as law
from ..world import stress
from ..world.frames import admit
from . import strict_price

OUT = Path(__file__).with_suffix(".json")
END = (7, 9, 10, 11)
MATCH = (5, 8, 9, 10)


def forks(links):
    """Source--A, A--B, then A--reader, B--reader in either order."""
    for i, edge in enumerate(links):
        for a, s in (edge, edge[::-1]):
            for j, ab in enumerate(links):
                if j <= i or a not in ab:
                    continue
                b = next(v for v in ab if v != a)
                for k, h in enumerate(links):
                    if k <= j or a not in h:
                        continue
                    m = next(v for v in h if v != a)
                    for last, p in enumerate(links):
                        if last <= j or b not in p:
                            continue
                        n = next(v for v in p if v != b)
                        if len({s, a, b, m, n}) == 5:
                            yield (i, j, k, last), (s, a, b, m, n)


def opening(stocks, edges):
    """Exact dyadic weights, also checked against the registered amplitudes."""
    for (word, f, tape), z in law.primary(stocks, edges, [0] * len(edges)).items():
        weight = prod(1 << abs(t[2] - t[3]) for t in tape)
        assert abs(abs(z) ** 2 * weight - 1) < 1e-12 and 16384 % weight == 0
        yield word, f, tape, 16384 // weight


def trit(incoming, electric):
    m, n = incoming[2:4]
    if m == n == 1:
        assert electric == 0
        return 2
    assert {m, n} == {1, 2}
    return int(electric != 0)


@cache
def detector(i, j, a, b, field):
    """Separate isolated terminal test. Doubles get no visit or hit."""
    if 6 in (a, b) or a == b:
        return 0.0
    assert i < j
    sector = law.Sector([(i, j)], {i: a, j: b}, [field])
    return float(abs(sector.evolve(1)[sector.words.index((b, a))]) ** 2)


def isolated(reg, layout, labels):
    names, links, _ = reg
    hits, sites = layout
    owners = sorted(sites)
    homes = [stress.BASE + names[u] for u in owners]
    admit(homes)
    stocks = [labels[sites.index(s)] for s in owners]
    seq = sorted(hits)
    path = [tuple(owners.index(i) for i in links[k]) for k in seq]
    grid = Counter()
    reads = [0.0, 0.0]
    for x, f, t, w in opening(stocks, path):
        answer = []
        for z, k in enumerate(hits[2:]):
            r = seq.index(k)
            i, j = path[r]
            answer.append(trit(t[r], f[r]))
            reads[z] += w * detector(homes[i], homes[j], x[i], x[j], f[r]) / 16384
        grid[tuple(answer)] += w
    assert len(grid) == 8 and (2, 2) not in grid and set(grid.values()) == {2048}
    return reads


def report():
    reg = names, edges, rows = stress.panel()
    start = {}
    code = list(zip(law.LOADS, law.Q, strict=True))
    for row in rows:
        for name, m, q in zip(
            row["owners"], row["incoming"], row["charges_in"], strict=True
        ):
            start.setdefault(name - stress.BASE, code.index((m, q)))
    stocks = [start[n] for n in names]
    templates = list(forks(edges))
    copies = []
    for trial in templates:
        ids, sites = trial
        copies.append(
            {
                "links": list(ids),
                "sites": [names[i] for i in sites],
                "hits": isolated(reg, trial, [6, 5, 6, 4, 1]),
            }
        )
    match = next(k for k in templates if k[0] == MATCH)
    assert [stocks[h] for h in match[1]] == [6, 5, 6, 4, 1]
    changed = isolated(reg, match, [6, 1, 6, 4, 1])
    grid, completion = Counter(), Counter()
    rates = [0.0] * 4
    other = Counter()
    extra = 0.0
    remote = Counter()
    for x, f, t, w in opening(stocks, edges):
        assert f[4] != 3 or f[3] == 0
        if f[3] != 0:
            continue
        bins = tuple(trit(t[k], f[k]) for k in END[:3])
        i, j = edges[11]
        remote[2 * int(2 not in bins) + int((x[i], x[j]) == (4, 5))] += w
        if f[4] != 3:
            continue
        record = bins + (trit(t[11], f[11]),)
        assert record.count(2) == 1
        assert (2 not in bins) == ((x[i], x[j]) == (4, 5))
        grid[record] += w
        for pos, k in enumerate(END):
            a, b = edges[k]
            if max(x[a], x[b]) < 6 and record[pos] != 2:
                assert (k, x[a], x[b], f[k]) == (9, 4, 1, 3)
                other[record] += w
                extra += (
                    w
                    * detector(stress.BASE + names[a], stress.BASE + names[b], 4, 1, 3)
                    / 4096
                )
                continue
            if max(x[a], x[b]) < 6:
                assert record[pos] == 2 and f[k] == 0
                assert (x[a], x[b]) == ((5, 1), (5, 4), (5, 1), (4, 5))[pos]
                completion[record] += w
            rates[pos] += (
                w
                * detector(
                    stress.BASE + names[a], stress.BASE + names[b], x[a], x[b], f[k]
                )
                / 4096
            )
    assert len(grid) == 32 and set(grid.values()) == {128}
    for rec in grid:
        assert other[rec] == (32 if rec[1] == 1 else 0)
        assert completion[rec] == (128 if rec.index(2) in (0, 3) else 64)
    groups = []
    for size in range(1, 5):
        tables = []
        for region in combinations(range(4), size):
            sub = Counter()
            for record, n in grid.items():
                sub[tuple(record[i] for i in region)] += n
            tables.append(
                sorted(Counter((int(2 in r), n) for r, n in sub.items()).items())
            )
        assert all(entry == tables[0] for entry in tables)
        groups.append([[a, n, count] for (a, n), count in tables[0]])
    return {
        "manifest": strict_price.registration()["manifest"],
        "forks": copies,
        "same_label_hits": changed,
        "by_region": groups,
        "guarded_hits": rates,
        "extra_at_9": extra,
        "weaker_guard": [remote[k] for k in range(4)],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
