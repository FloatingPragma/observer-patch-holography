"""Static charge differences and a four-interval spherical test."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from math import acosh, atanh, cosh, sinh
import json
from pathlib import Path

import networkx as nx

from ....light_area.collective import pilot
from ......electric import CHARGE_THIRDS as CHARGE, swap_term

HERE = Path(__file__).resolve().parent
KAPPA = 18


def digest(x):
    return sha256(json.dumps(x, separators=(",", ":")).encode()).hexdigest()


def separate(edges):
    """Partition the cut into exactly the maximum degree many matchings."""
    colors = max(Counter(x for e in edges for x in e).values())
    batches = [set() for _ in range(colors)]
    for a, b in sorted(edges):
        left = {i for i, m in enumerate(batches) if not any(u == a for u, v in m)}
        right = {i for i, m in enumerate(batches) if not any(v == b for u, v in m)}
        if left & right:
            batches[min(left & right)].add((a, b))
            continue
        i, j = min(left), min(right)
        component = nx.node_connected_component(
            nx.Graph(sorted(batches[i] | batches[j])), a
        )
        assert b not in component
        for edge in sorted(batches[i] | batches[j]):
            if edge[0] in component:
                batches[i].symmetric_difference_update({edge})
                batches[j].symmetric_difference_update({edge})
        batches[j].add((a, b))
    return [sorted(m) for m in batches]


def div(d):
    z = Counter()
    for (u, v), f in d.items():
        z[u] += f
        z[v] -= f
    return Counter({k: v for k, v in z.items() if v})


def orient(a, b):
    return ((a, b), 1) if a < b else ((b, a), -1)


def launch(batch, tree):
    labels = {v: 4 for v in tree}
    assert len({v for e in batch for v in e}) == 2 * len(batch)
    for a, b in batch:
        labels[b] = 1
    # Place enough negative singles and additional colours off the cut.
    extra = (-len(batch)) % 3
    spare = sorted(set(tree) - {x for edge in batch for x in edge})
    for v in spare[:extra]:
        labels[v] = 2
    for v in spare[extra : extra + (len(batch) + extra) // 3]:
        labels[v] = 5
    charge = {v: CHARGE[i] for v, i in labels.items()}
    initial = {}
    for u, v in reversed(list(tree.edges())):
        edge, sign = orient(u, v)
        initial[edge] = -sign * charge[v]
        charge[u] += charge[v]
    assert charge[pilot.HOME] == 0
    assert div(initial) == Counter(
        {v: CHARGE[i] for v, i in labels.items() if CHARGE[i]}
    )
    out = initial.copy()
    delta = {}
    for a, b in batch:
        e, sign = orient(a, b)
        f = sign * out.get(e, 0)
        z = swap_term(labels[a], labels[b], f)
        labels[a], labels[b] = z.left, z.right
        out[e] = sign * z.flux
        delta[e] = out[e] - initial.get(e, 0)
        assert delta[e] == sign and z.amplitude == 1 and z.collar is None
    assert div(out) == Counter({v: CHARGE[i] for v, i in labels.items() if CHARGE[i]})
    # Subtract the measured linear background work of the same transfer.
    work = sum(
        out[e] ** 2 - initial.get(e, 0) ** 2 - 2 * initial.get(e, 0) * x
        for e, x in delta.items()
    )
    assert work == len(batch)
    return delta, work


def classify(ns):
    a, b, c = map(F, ns[:3])
    z = (a + b) * (b + c) / (4 * b * b)
    verdict = "nonpositive"
    if z > 1:
        verdict = (
            "finite" if b > a and b / a + a / b > 4 * z - 2 else "no positive origin"
        )
    return z, verdict


def prediction(z, b, c):
    return 4 * z * c * c / (b + c) - c


def read(root=None):
    src, cols, n, _, _, rows, g, _, _ = pilot.geometry(root)
    ds = nx.single_source_shortest_path_length(g, pilot.HOME)
    rim = min(ds[x] for x in ds if any(v not in rows and s != 3 for v, _, s in rows[x]))
    assert rim == 39
    tree = nx.bfs_tree(g, pilot.HOME, sort_neighbors=sorted)
    crossings = defaultdict(list)
    for u, v in g.edges():
        if ds[u] > ds[v]:
            u, v = v, u
        if ds[u] < ds[v]:
            assert ds[v] == 1 + ds[u]
            crossings[ds[u]].append((u, v))
    cuts = []
    armed = {}
    for i in range(1, rim):
        edges = sorted(crossings[i])
        groups = separate(edges)
        changes = {}
        cost = 0
        for group in groups:
            change, even = launch(group, tree)
            assert changes.keys().isdisjoint(change)
            changes.update(change)
            cost += even
        assert cost == len(changes) == len(edges)
        q = div(changes)
        assert sum(y for v, y in q.items() if ds[v] == i) == cost
        # Check the entire field, including unchanged edges.
        for a, b in g.edges:
            e, s = orient(a, b)
            assert s * changes.get(e, 0) == int(ds[a] <= i) - int(ds[b] <= i)
        assert all(
            not sum(x * changes.get(e, 0) for e, x in col.items()) for col in cols
        )
        cuts.append(
            dict(
                layer=i,
                sizes=list(map(len, groups)),
                digest=digest(groups),
                transferred=cost,
                normalized_work=str(F(1, 2 * KAPPA * cost)),
            )
        )
        if 4 <= i <= 7:
            armed[i] = groups
    ns = [c["transferred"] for c in cuts]
    windows = []
    for i in range(len(ns) - 3):
        a, b, c, d = ns[i : i + 4]
        z, grade = classify([a, b, c])
        pane = dict(start=i + 1, cosh_squared=str(z), origin=grade)
        if grade == "finite":
            h = acosh(float(z) ** 0.5)
            start = atanh(sinh(2 * h) / (b / a - cosh(2 * h)))
            pane.update(
                h=round(h, 12),
                first_in_steps=round(start / h, 12),
                curvature_times_step_squared=round(3 * h * h, 12),
                predicted=str(prediction(z, b, c)),
                actual=d,
            )
        windows.append(pane)
    controls = []
    for i, groups in armed.items():
        changes = dict(orient(a, b) for batch in groups for a, b in batch)
        direct = list(pilot.direct(cols, n, changes, 2))
        assert all({e: v for e, v in r.items() if v} == changes for r in direct)
        for weight in (0, 2):
            varied = changes.copy()
            edge = next(e for e in sorted(changes) if any(e in col for col in cols))
            varied[edge] *= weight
            follow = next(iter(pilot.direct(cols, n, varied, 1)))
            assert follow[edge] != varied[edge]
            controls.append([i, weight, list(edge), str(follow[edge] - varied[edge])])
    return dict(
        release=src["release"],
        manifests=src["manifests_sha256"],
        ports=src["ports_sha256"],
        centre=pilot.HOME,
        first_incomplete=rim,
        cuts=cuts,
        windows=windows,
        bookings={str(k): v for k, v in armed.items()},
        controls=controls,
    )


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--mounted", type=Path)
    if not __debug__:
        raise RuntimeError("Enable the receipt checks.")
    print(json.dumps(read(ap.parse_args().mounted), indent=2))
