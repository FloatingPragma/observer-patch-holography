"""Price the same bookings on two endings and separate the detector's debit."""

from collections import Counter
from fractions import Fraction as F
import numpy as np
import json
from math import sin, cos, pi
from pathlib import Path
import sys

import networkx as nx
from ..material_loss import measure as m

HERE = Path(__file__).resolve().parent
OFFSET = HERE.parents[1] / "row_14" / "independent_offset" / "result.json"
swap = m.src.prior.swap_term


def road(g, row):
    (a, b, x, y), pairs = m.LAYOUTS[row["layout"]]
    keep = (
        set(sum(pairs, ()))
        | {a, x, (b, y)[row["charge"] // 3]}
        | set(row["other_upper"])
    )
    dist = nx.multi_source_dijkstra_path_length(g, row["changed"], weight=None)
    graph = g.subgraph([i for i in g if i not in keep and dist[i] >= 3])
    left, right = row["destinations"]
    # Lift path parity to a second copy. Take the least number of
    # contact bookings with two equal-length arms.
    lift = nx.tensor_product(graph, nx.path_graph(2))
    lengths = nx.single_source_shortest_path_length(lift, (right, 0))
    v = (left, 0)
    path = [left]
    while lengths[v]:
        v = min(w for w in lift[v] if lengths[w] == lengths[v] - 1)
        path.append(v[0])
    assert len(set(path)) == len(path) and len(path) % 2 == 1 and path[-1] == right
    return path


def apply(stocks, p):
    report = []
    for i, j in zip(p, p[1:]):
        left, right = stocks[i], stocks[j]
        step = swap(left, right)
        assert step.flux == 0 and step.amplitude == 1
        assert left in (0, 4) and right in (0, 4)
        stocks[i], stocks[j] = step.left, step.right
        report.append((i, j, left, right))
    return tuple(report)


def charge_controls(u):
    # Signed milli-price probes from the independent-offset experiment.
    return [
        -50 * int(u[56] == 5 and u[52] in (1, 2, 3)),
        -50 * int(u[56] == 5 and u[52] in (1, 2, 3)) - 50 * int(u[40] == 5),
        20 * int(u[56] == 5 and u[55] in (1, 2, 3)),
        sum(int(x != 0) for x in u) + 0.09 * sum(m.src.prior.Q[x] for x in u) / 3,
    ]


def prepare(g, geometry, layout, t, side, start):
    """Common staging from the sharp release, one field step before each swap."""
    chart, c, area, D = geometry
    (a, b, x, y), pairs = layout
    stocks = [0] * 80
    for i in sum(pairs, ()):
        stocks[i] = 1
    stocks[a] = stocks[b] = 6
    Q = m.src.prior.Q
    E = np.linalg.lstsq(D, [Q[z] for z in stocks], rcond=None)[0]
    F = np.zeros(len(area))

    def write(i, j, f):
        E[chart.seams.index(tuple(sorted((i, j))))] += f if i < j else -f

    for i, j, r in [(a, x, t), (b, y, side)]:
        stocks[i], stocks[j] = (4, 5) if r else (5, 4)
        write(i, j, 3 * r)

    def energy():
        v = F / area
        return (E @ E + F @ v - E @ c @ v / 3) / 18

    W = energy()
    peak = 0.0
    logs = []

    def emit(i, j):
        nonlocal E, F, peak
        F -= c.T @ E / 3
        E += c @ (F / area) / 3
        out = swap(stocks[i], stocks[j])
        write(i, j, out.flux)
        stocks[i], stocks[j] = out.left, out.right
        assert np.max(np.abs(D @ E - [Q[z] for z in stocks])) < 1e-10
        peak = max(peak, energy() - W)
        logs.append([i, j, int(out.flux)])

    left = [k for k in g if stocks[k] == 4 and start[k] == 0]
    right = [k for k in g if stocks[k] == 0 and start[k] == 4]
    for u, v in zip(sorted(left), sorted(right), strict=True):
        # Prefer fewer occupied intermediates, then fewer hops.
        def cost(i, j, e):
            return 1 + 80 * int(stocks[j] != 0)

        path = nx.shortest_path(g, u, v, weight=cost)
        edges = list(zip(path, path[1:]))
        for i, j in edges + edges[-2::-1]:
            emit(i, j)
    assert stocks == start
    return dict(
        steps=logs, peak=round(float(peak), 10), end=round(float(energy() - W), 10)
    )


# Spare approaches the replacement while the occupied triple still passes.
SPARE = {
    "A": [
        ([40, 43, 41, 58, 76, 79, 77, 38, 39, 36, 74, 75, 72], 59),
        ([40, 43, 42, 60, 26, 65, 67, 64, 46], 30),
    ],
    "B": [([49, 46, 47, 44, 40, 56], 51), ([49, 69, 30, 31, 29, 70, 32, 35, 33], 10)],
    "C": [
        ([52, 48, 51, 49, 46, 64, 67, 65, 26, 60, 63, 61], 57),
        ([52, 55, 53, 73, 75, 74, 36, 39, 37, 78], 38),
    ],
}


def handover(g, name, t, start, low, old, pairs):
    path, exit_site = SPARE[name][t]
    assert nx.is_simple_path(g, path) and g.has_edge(old, exit_site)
    assert len({old, exit_site, *path[-2:]}) == 4
    z = start.copy()

    def check():
        weak = {i for i, w in enumerate(z) if w in (4, 5)}
        assigned, parts = m.statuses(g, pairs, weak, low, 0)
        assert len(assigned) == 1 and parts == [1]

    check()
    for i, j in zip(path, path[1:]):
        assert z[i] == 4 and z[j] == 0
        apply(z, [i, j])
        if j == path[-1]:
            # One disjoint appointment. No intermediate report.
            assert z[old] == 4 and z[exit_site] == 0
            apply(z, [old, exit_site])
        check()
    return dict(spare=path, depart=[old, exit_site])


def compare(g, row, geometry):
    p = road(g, row)
    d = len(p) // 2
    arms = [p[d::-1], p[d:]]
    name = row["layout"]
    side = row["charge"] // 3
    (a, b, x, y), pairs = m.LAYOUTS[name]
    ring = set().union(*(g[v] for v in sum(pairs, ()))) - set(sum(pairs, ()))
    assert {frozenset(e) for e in g.subgraph(ring).edges} == {frozenset((a, x))}
    assert p[d] not in ring
    replacements = []
    route_law = [Counter(), Counter()]
    controls = []
    prep = []
    endpoints = []
    i, h = row["comparison"][::3]
    for t in range(2):
        low = {(a, x)[t], (b, y)[side]}
        site = row["other_upper"][t]
        occupied = set(sum(pairs, ())) | low | {site}
        assert not occupied.intersection(p)
        u = [0] * 80
        for k in occupied:
            u[k] = 5 if k in low else 4 if k == site else 1
        u[arms[t][-1]] = 4
        start = u.copy()
        if side == 0:
            assert site not in ring
            replacements.append(handover(g, name, t, start, low, arms[t][-1], pairs))
        else:
            assert site in ring
        before = charge_controls(start)
        prep.append(prepare(g, geometry, m.LAYOUTS[name], t, side, start))
        # Optional common entrance from the intact endpoint. Use fresh
        # controllers from the fork onwards for history comparisons.
        prefix = apply(u, arms[t][::-1])
        assert u[p[d]] == 4 and len(prefix) == d
        bills = []
        for r in range(2):
            v = u.copy()
            order = apply(v, arms[r]) + apply(v, arms[1 - r])
            assert [e[2:] for e in order] == [(4, 0)] * d + [(0, 0)] * d
            bills.append(Counter(e[:2] for e in order))
            route_law[t ^ r][order] += 1
            assert charge_controls(v) == before
            assert (v == start) == (r == t)
            assert v[arms[r][-1]] == 4
            weak = low | {site, arms[r][-1]}
            tagged, parts = m.statuses(g, pairs, weak, low, side)
            assert (len(tagged), parts) == ((1, [1]) if t == r else (0, []))
            expected = dict(row["intact_rule"])[v[i]]
            lost = bool(v[h] == 4) != (expected == h)
            assert lost == (t != r)
            endpoints.append([v[i], v[h], int(lost)])
            # An inverse route restores every material label after either
            # result. Route applied reversibly, not a reconstruction.
            apply(v, arms[1 - r][::-1])
            apply(v, arms[r][::-1])
            apply(v, arms[t])
            assert v == start
        assert bills[0] == bills[1] and sum(bills[0].values()) == 2 * d
        controls.append(before)
    assert route_law[0] == route_law[1] and len(route_law[1]) == 2
    return dict(
        layout=name,
        charge=row["charge"],
        path=p,
        depth=d,
        bookings=2 * d,
        neighbours=sorted(ring),
        replacements=replacements,
        active=d,
        zero_writes=2 * d,
        readings=endpoints,
        controls=controls,
        staging=prep,
    )


def bridge(g, reader):
    # Each separate store copy contains a paying and a receiving leaf.
    # All unlisted holders are vacant. The joint exchange also preserves
    # the field work on every excited sector.
    tips = tuple(range(1, 7))
    pair = ((12, 16), (17, 19))
    assert set(g[12]) == {16} and set(g[19]) == {17}

    def price(i, j):
        return reader.work((tips, (i, j)))

    W = price(12, 17)
    payer = price(16, 17) - W
    receiver = price(12, 19) - W
    assert payer == -F(1, 2) and receiver == -payer and price(16, 19) == W
    assert swap(5, 0).flux == 3
    # Bridge charge controls are sharp, stationary and can be counted.
    levels = [0, 1, 75, 76]
    rows = []
    for k in levels:
        amount = k * receiver
        phase = float(amount) / 6
        principal = (phase + pi) % (2 * pi) - pi
        rows.append(
            [
                k,
                float(amount),
                round(cos(phase), 12),
                round(-sin(phase), 12),
                round(6 * principal, 12),
            ]
        )
    assert F(75, 2) < 12 * pi < F(76, 2)
    return dict(
        contacts=[list(edge) for edge in pair],
        tips=list(tips),
        delta=[str(payer), str(receiver)],
        levels=rows,
    )


def run(mounted=False):
    source = m.src.prior.loc.src
    t, c, area, D, _, sha = source.chart(1, mounted)
    g = nx.Graph(t.seams)
    file = m.HERE / "result.json"
    prior = json.loads(file.read_bytes())
    old = json.loads(OFFSET.read_bytes())
    assert prior["manifest_sha256"] == old["manifest_sha256"] == source.PINS[0]
    assert prior["archive_sha256"] == old["archive_sha256"] == sha
    assert old["prior_sha256"] == prior["prior_sha256"]
    assert old["targets"][0]["rows"][0]["nine_milli"][1] == -50
    rows = [
        compare(g, r, (t, c.toarray(), area, D.toarray())) for r in prior["matched"]
    ]
    assert all(v[-1] == 10 for r in rows for v in r["controls"])
    for j in (0, 2):
        for k in range(2):
            # First two controls at equilibrium, independent of the
            # additional uncharged moves defining the matched endpoints.
            N = rows[j]["controls"][k]
            P = rows[j + 1]["controls"][k]
            assert [N[i] - P[i] for i in (0, 1)] == [
                old["targets"][j // 2]["rows"][k]["paired_milli"][i] for i in (2, 1)
            ]
    return dict(
        release=prior["release"],
        manifest_sha256=source.PINS[0],
        archive_sha256=sha,
        prior_sha256=source.digest(file),
        offset_sha256=source.digest(OFFSET),
        records=rows,
        door_work=0,
        peak_field_work=0,
        route_tv=0,
        joined_tv=1,
        bank=bridge(g, m.src.prior.Meter(g)),
        receiver_debits=[0, 38, -38],
        mean_per_selected=19,
        mean_per_attempt="38/135",
    )


if __name__ == "__main__":
    result = run("--mounted" in sys.argv)
    file = HERE / "result.json"
    if "--write" in sys.argv:
        file.write_text(json.dumps(result, indent=2) + "\n")
    assert json.loads(file.read_bytes()) == result
    print("Verified neutral paths, reverse routes and paired bridge transfers.")
