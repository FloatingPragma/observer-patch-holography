"""Overlapping charge questions after one v4 release on three matched pairs."""

import json
from itertools import combinations, pairwise, product
from math import cos, log, pi, sin, sqrt
from pathlib import Path

import networkx as nx

from ...dynamics import Sector
from . import q_release as q

OUT = Path(__file__).with_suffix(".json")
GUIDE = "GABCDEHJKLF"
PAIRS = ("AJ", "DL", "BC")
HOMES = "".join(PAIRS)
TREE = (*PAIRS, "AB", "CD")
UNIONS = tuple(a + d + s for a, d, s in product("AJ", "DL", ("", "B")))


def apparatus():
    p, h, _, _ = q.apparatus()
    h.update(I=1597177766, M=1597177435, N=1597177741)
    order = {GUIDE[i] + GUIDE[j]: priority for i, j, *_, priority in p.reg["edges"]}
    assert [order[e] for e in TREE] == [23, 23, 40, 42, 43]
    edges = [(h[i], h[j]) for i, j in TREE]
    sector = Sector(
        edges, {h[i]: 5 if i in "ADB" else 1 for i in HOMES}, [-2, -2, -2, 1, -1]
    )
    assert sector.layers == ((0, 1, 2), (3, 4))
    external = {"AG": -2, "GI": -1, "DE": -2, "EH": -1, "JM": -1, "LN": -1}
    for edge in (*TREE, *external):
        a, b = map(h.get, edge)
        assert b in p.chart.rows[a] and a in p.chart.rows[b]
    for w, flux in zip(sector.words, sector.fluxes, strict=True):
        labels = dict(zip(sector.owners, w, strict=True))
        labels.update({h[i]: 1 for i in "GIEHMN"})
        fields = {**dict(zip(TREE, flux, strict=True)), **external}
        e = {}
        for (i, j), v in fields.items():
            e[h[i], h[j]] = v
            e[h[j], h[i]] = -v
        q.sm.fd.bs.fr.check_charges(e, labels)
    return sector, h, p.faces["runs"]["level202-r3000"]


def outputs(sector, h):
    """The 8 orders with exactly one lower per contact."""
    for k, word in enumerate(sector.words):
        sites = {n for n in HOMES if word[sector.owners.index(h[n])] == 5}
        if all(len(sites.intersection(z)) == 1 for z in PAIRS):
            yield k, sites


def trial(sector, h, angle, which=(0, 1), phase=1):
    launch = sector.launch()
    launch[0] = cos(angle)
    other = 0
    for i in which:
        other = sector.swaps[i, other]
    launch[other] = -phase * sin(angle)
    psi = sector.evolve(1, launch)
    p = {
        "".join(sorted(sites)): float(abs(psi[k]) ** 2)
        for k, sites in outputs(sector, h)
    }
    assert abs(sum(p.values()) - 1) < 1e-13
    return psi, p


def crossing(sector, psi, tree=TREE, homes=HOMES):
    """Read one exchange sign after routing, on fresh copies."""
    graph = nx.Graph()
    for i, (x, y) in enumerate(tree):
        graph.add_edge(x, y, edge=i)
    signs = {}
    for a, b in combinations(homes, 2):
        path = nx.shortest_path(graph, a, b)
        walk = [graph[x][y]["edge"] for x, y in pairwise(path)]
        state = psi
        for i in walk[:-1]:
            state = state[sector.swaps[i]]
        signs[a + b] = sector.work(state, [walk[-1]])["swap_means"][0]
    return signs


def boundary(signs, region):
    return sum(v for (i, j), v in signs.items() if (i in region) != (j in region)) / 2


def entropy(p, region, split):
    """Either one aggregate, or separate the last contact's report."""
    parts = (
        (region,) if not split else (set(region) - set("BC"), set(region) & set("BC"))
    )
    rates = {}
    for sites, prob in p.items():
        word = tuple(len(set(sites) & set(r)) for r in parts)
        rates[word] = rates.get(word, 0) + prob
    return -sum(r * log(r) for r in rates.values() if r > 0)


def splits(region):
    """Holders whose matched partner lies outside the region."""
    return [a if a in region else b for a, b in PAIRS if (a in region) != (b in region)]


def edge_value(signs, region):
    """Mean log multiplicity from separately measured exchanges."""
    split = splits(region)
    m = len(split)
    if m < 2:
        return 0.0
    return log(m) / (m - 1) * sum(1 - signs[a + b] for a, b in combinations(split, 2))


def phase_sources(sector, h):
    """Each pair receives one of two opposite quarter-turn phases."""
    for s in product((-1, 1), repeat=3):
        launch = sector.launch()
        for i, side in enumerate(s):
            launch = (launch + 1j * side * launch[sector.swaps[i]]) / sqrt(2)
        psi = sector.evolve(1, launch)
        yield (
            s,
            launch,
            psi,
            {
                "".join(sorted(sites)): float(abs(psi[k]) ** 2)
                for k, sites in outputs(sector, h)
            },
            crossing(sector, psi),
        )


def mixed(sources, which, bias):
    i, j = which
    sharp = {}
    exchange = {}
    for s, _, _, p, signs in sources:
        weight = (1 + bias * s[i] * s[j]) / 8
        for bank, values in ((sharp, p), (exchange, signs)):
            for name, value in values.items():
                bank[name] = bank.get(name, 0.0) + weight * value
    return sharp, exchange


def three_changes(sector, h):
    sources = list(phase_sources(sector, h))
    result = {}
    for i, j in combinations(range(3), 2):
        rows = []
        for t in (-0.5, 0, 0.5):
            p, signs = mixed(sources, (i, j), t)
            rows.append(
                [
                    t,
                    entropy(p, "ADB", False),
                    entropy(p, "ADB", True),
                    boundary(signs, "ADB"),
                    edge_value(signs, "ADB"),
                ]
            )
        result[PAIRS[i] + "_" + PAIRS[j]] = rows
    return result


def report():
    sector, h, pin = apparatus()
    runs = {}
    for name, angle, phase in (
        ("quarter", -pi / 12, 1),
        ("half", 0, 1),
        ("three_quarters", pi / 12, 1),
        ("phase_control", pi / 12, 1j),
    ):
        psi, p = trial(sector, h, angle, phase=phase)
        signs = crossing(sector, psi)
        runs[name] = {
            "sharp": p,
            "active": sector.work(psi, [0, 1, 2]),
            "exchange": signs,
            "unions": {
                r: [boundary(signs, r), entropy(p, r, False), entropy(p, r, True)]
                for r in UNIONS
            },
        }
    return {
        "manifest": pin,
        "addresses": {n: h[n] for n in HOMES + "GIEHMN"},
        "unions_columns": ["crossing_half_sum", "one_total_nats", "retained_pair_nats"],
        "runs": runs,
        "mixed_ADB_columns": [
            "phase_bias",
            "one_total_nats",
            "retained_pair_nats",
            "crossing_half_sum",
            "log_multiplicity_nats",
        ],
        "mixed_ADB": three_changes(sector, h),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
