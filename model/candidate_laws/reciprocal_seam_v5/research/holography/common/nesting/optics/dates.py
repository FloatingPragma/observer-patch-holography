"""Two extra local lists, arbitrary reciprocal delays and a quadratic lapse test."""

import json
from itertools import combinations, pairwise
from pathlib import Path

import networkx as nx
from flint import acb, ctx, fmpz_mat
from flint import fmpq as Q

from ...consensus import response
from ..angular import survey
from ..angular.survey import panel

HERE = Path(__file__).resolve().parent
NESTED = "8224b59effd5d19dc455358d1a0db7c483a2dc7be0b3fee7f602b54abc6aa9a3"
CENTRE = 1113
ODD = (1107, 1118)
PHASE = (796, 790)
HOLD = (790, 1113)


def setup():
    reg, words, matched = response.load()
    reg = response.tree(reg)
    nested = panel.read(HERE.parent / "records.json", NESTED)
    assert reg["sha256"] == nested["files"]["manifest.json"] == survey.PIN
    assert matched == nested["archive"] == 340
    pairs = [(a, b) for kind, a, b, *_ in nested["pairs"] if kind == "changes"]
    assert len(set(pairs)) == len(pairs) == 98
    for a, b in pairs:
        assert [i for i in range(16) if words[a][i] != words[b][i]] == [11]
        assert words[a][4] == 3 and words[a][11] == 0 and words[b][11] == -3
    slots, m = response.calendar(reg, 0)
    assert m == 5
    g = nx.Graph()
    for k, v in slots.items():
        i, j = reg["order"][k][1:]
        g.add_edge(i, j, slot=v)
    assert nx.is_tree(g) and sorted(g) == reg["sites"]
    return reg, words, pairs, g


def first(g, i, j):
    p = nx.shortest_path(g, i, j)
    s = [g[a][b]["slot"] for a, b in pairwise(p)]
    return 1 + sum(a > b for a, b in pairwise(s))


def topology(g):
    return {
        (i, j): (first(g, i, j), first(g, j, i))
        for i in sorted(g)
        for j, d in nx.single_source_shortest_path_length(g, i, cutoff=2).items()
        if d
    }


def triangle_rank(sites, times):
    rows = []
    for i, j, k in combinations(sites, 3):
        if any(p not in times for p in [(i, j), (j, k), (k, i)]):
            continue
        row = {
            i: times[i, j] - times[i, k],
            j: times[j, k] - times[j, i],
            k: times[k, i] - times[k, j],
        }
        rows.append([row.get(s, 0) for s in sites])
    return fmpz_mat(rows).rank()


def design(g, dates):
    edges = nx.Graph()
    edges.add_nodes_from(g)
    for i, j in combinations(sorted(g), 2):
        if dates.get((i, j)) == 2:
            edges.add_edge(i, j)
    even = sorted(nx.node_connected_component(edges, CENTRE))
    assert len(even) == 9 and nx.number_connected_components(edges) == 2
    assert triangle_rank(sorted(g), dates) == 13
    parity = sorted(set(g) - set(even))
    assert set(ODD) <= set(parity) and edges.has_edge(*ODD)
    p = survey.rays()
    p[CENTRE] = (0, 0, 0)
    m = {k: [survey.z.UNIT**2, *survey.row(p[k], True)[0]] for k in g}
    mat = fmpz_mat([m[k] for k in even])
    null, n = mat.nullspace()
    assert mat.rank() == 9 and n == 1
    vals = {k: int((fmpz_mat([m[k]]) * null)[0, 0]) for k in g}
    assert all(vals[k] == 0 for k in even)
    assert vals[1107] * vals[1118] < 0
    triples = []
    for i, j in [*nx.minimum_spanning_tree(edges.subgraph(even)).edges(), ODD]:
        a, b, c = nx.shortest_path(g, i, j)
        triples.append([a, b, c])
    assert len(triples) == 9
    # A single three-hop reverse pair closes the remaining alternating freedom.
    full = dates.copy()
    for pair in ((796, 1118), (1118, 796)):
        full[pair] = nx.shortest_path_length(g, *pair)
        assert full[pair] == 3
    assert triangle_rank(sorted(g), full) == 14
    return {
        "rank": 13,
        "rank_with_796_1118": 14,
        "even": even,
        "odd": parity,
        "triangles": triples,
        "odd_null_rel_1118": {str(k): round(vals[k] / vals[1118], 9) for k in parity},
    }


def signal(plan, word, j=-3):
    """Columns of successive returns and rows in the same Gauss sector."""
    root, route, steps, idle = plan
    v = [0] * 15
    for i, k, s, a in route:
        v[k] = v[i] + j * (j + 2 * a * word[s])
    gates = [
        (
            [(x, y, *response.gate(v[x], v[y])) for x, y in pairs],
            [(i, response.phase(v[i])) for i in wait],
        )
        for pairs, wait in zip(steps, idle, strict=True)
    ]

    def iterate(layers, stops):
        a = [acb(int(i == root)) for i in range(15)]
        out = [a[:]]
        for _ in range(stops):
            for active, parked in layers:
                for i, f in parked:
                    a[i] *= f
                for x, y, p, q, b in active:
                    a[x], a[y] = p * a[x] + b * a[y], b * a[x] + q * a[y]
            out.append(a[:])
        return out

    return iterate(gates, 3), iterate(gates[::-1], 2)


def trial(reg, dates, words, j=-3):
    sites = reg["sites"]
    records = {}
    for i, s in enumerate(sites):
        plan = response.topology(reg, s)
        targets = [
            (t, sites.index(t), a, b)
            for (start, t), (a, b) in dates.items()
            if start == s
        ]
        for k, word in enumerate(words):
            cols, rows = signal(plan, word, j)
            for t, u, a, b in targets:
                if a == 2:
                    assert cols[1][u] == 0
                if b == 2:
                    assert rows[1][u] == 0
                z = cols[a][u] * rows[b][u]
                joint = abs(z) ** 2
                contrast = (
                    joint + abs(cols[a + b][i] - z) ** 2 - abs(cols[a + b][i]) ** 2
                )
                records.setdefault((s, t), []).append((contrast, joint))
    return records


def lower(values):
    values = list(values)
    n = int(min(float(abs(v)) for v in values) * 10**12) - 1
    assert n > 0 and all(abs(v) * 10**12 > n for v in values)
    return n


def observations(reg, words, pairs, g):
    ab = topology(g)
    records = trial(reg, ab, words)
    delays = {(s, t): a + b - 1 for (s, t), (a, b) in ab.items()}
    assert all(k == nx.shortest_path_length(g, *p) for p, k in delays.items())
    assert len(delays) == 60
    controls = trial(reg, ab, [words[340]], j=0)
    assert controls[790, 796][0][0].contains(0) and controls[790, 796][0][1] > 0.1
    assert len(records) == len(ab)
    x, y = records[PHASE], records[HOLD]
    a, b = pairs[0]
    for l, r in pairs:
        for outputs in (x, y):
            for u, v in ((l, a), (r, b)):
                assert abs(outputs[u][0] - outputs[v][0]) < 1e-30
        assert abs(x[l][1] - x[r][1]) < 1e-30

    def pair_values(key):
        return [[round(float(h), 12) for h in records[key][idx]] for idx in (a, b)]

    initial = lower(p for rates in records.values() for p, q in rates)
    mixture = lower(
        (3 * rates[i][0] + 2 * rates[j][0]) / 5
        for rates in records.values()
        for i, j in pairs
    )
    joint = lower(q for rates in records.values() for p, q in rates)
    assert initial > 0 and mixture > 0
    return {
        "manifest": survey.PIN,
        "nested": NESTED,
        "archive": 340,
        "matched_pairs": len(pairs),
        "source_probe": {
            "796_790": pair_values(PHASE),
            "790_1113": pair_values(HOLD),
            "mixed_held": round(float((3 * y[a][0] + 2 * y[b][0]) / 5), 12),
        },
        "two_list_maximum_delay": {
            "directed": len(ab),
            "signed_trials": len(ab) * len(words),
            "absolute_contrast_lower_e12": initial,
            "mixture_lower_e12": mixture,
            "joint_lower_e12": joint,
            "equal_charge_790_796_joint": float(controls[790, 796][0][1]),
        },
        "relative_clocks": design(g, delays),
    }


def censor(g):
    # A control on clock conversion, not a change in any native exchange.
    p = survey.rays()
    p[CENTRE] = (0, 0, 0)
    r2 = {i: Q(survey.squared(p[i]), survey.z.UNIT**2) for i in g}
    dist = dict(nx.all_pairs_shortest_path_length(g))
    assert max(r2.values()) < 25
    examples = []
    for sign in [-1, 0, 1]:
        a = Q(sign, 1000)
        times = [
            (d, (1 + a * r2[i]) * Q(24, 25) * d)
            for i, row in dist.items()
            for k, d in row.items()
            if i != k
        ]
        assert all(d - 1 < t <= d for d, t in times)

        def v(r, a=a):
            return r**3 / 3 + 3 * a * r**5 / 5 + 3 * a * a * r**7 / 7 + a**3 * r**9 / 9

        l, h = Q(0), Q(2)
        for _ in range(48):
            m = (l + h) / 2
            if v(m) > Q(1, 3):
                h = m
            else:
                l = m

        def area(r, a=a):
            return r * r * (1 + a * r * r) ** 2

        assert v(l) <= Q(1, 3) <= v(h) and 1 + 3 * a * h * h > 0
        U = 10**10
        bounds = [int((area(l) * U).floor()) / U, int((area(h) * U).ceil()) / U]
        examples.append(
            {
                "quadratic": str(a),
                "same_bins": len(times),
                "unit_volume_radius_area_ratio": bounds,
            }
        )
    return examples


def run():
    old = ctx.prec
    try:
        ctx.prec = response.PREC
        reg, words, pairs, g = setup()
        return observations(reg, words, pairs, g) | {"censoring_control": censor(g)}
    finally:
        ctx.prec = old


if __name__ == "__main__":
    (HERE / "result.json").write_text(json.dumps(run(), indent=2) + "\n")
