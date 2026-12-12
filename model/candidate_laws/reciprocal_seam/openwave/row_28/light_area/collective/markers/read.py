"""Which launch marks survive pooling on the measured Level 202 rims?"""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import networkx as nx

from model.candidate_laws.reciprocal_seam.openwave.row_28.light_area.collective import (
    pilot,
    single,
    cover,
)

HERE = Path(__file__).resolve().parent


def kick(cols, graph, outer, inner):
    e = min(cols[outer].keys() & cols[inner].keys())
    path, held, signal = pilot.book(graph, e)
    polarity = cols[outer][e] * signal[e]
    return dict(path=path, held=held, sign=polarity), {e: signal[e] * polarity}


def rim(cols, i, x):
    return sum(s * x.get(e, 0) for e, s in cols[i].items())


def response(cols, n, layers, x):
    ans = {}
    for layer, now in zip(
        layers, [x, *pilot.direct(cols, n, x, len(layers) - 1)], strict=True
    ):
        ans.update({i: rim(cols, i, now) for i in layer})
    return ans


def pulse_check(cols, graph, n, layers, gram, k):
    """Tag one rim on group 2. At group 3 read one step and two."""
    results = []
    for i in layers[1]:
        inner = min(j for j in layers[0] if j in gram[i])
        book, signal = kick(cols, graph, i, inner)
        assert [j for j in layers[1] if rim(cols, j, signal)] == [i]
        assert rim(cols, i, signal) == 1
        a, b = pilot.direct(cols, n, signal, 2)
        entries = []
        for j in layers[2]:
            assert not rim(cols, j, signal)
            y = rim(cols, j, a)
            assert y == -gram[j].get(i, 0) * k[i]
            if y or rim(cols, j, b):
                entries.append([j, str(y), str(rim(cols, j, b))])
        results.append(dict(rim=i, trial=book, third_group=entries))
    assert [
        r["rim"] for r in results if all(x[1] == "0" for x in r["third_group"])
    ] == [2, 10]
    return results


def triangular(group, weights):
    """Return four detector labels in triangular order with normalized diagonal."""
    known = set()
    solution = []
    for j in (3, 5, 4, 1):
        frac, i = max(
            (weights[i][j] / sum(weights[i].values()), i)
            for i in group
            if weights[i].keys() <= known | {j} and j in weights[i]
        )
        assert frac > 0
        solution.append([j, i, str(frac)])
        known.add(j)
    return solution


def census(k, indices):
    return [
        [str(v), count] for v, count in sorted(Counter(k[i] for i in indices).items())
    ]


def margins(gram, dist, rows, k):
    """Bound normalized diagonal entries by signed interval propagation."""
    panel = json.loads((pilot.HERE / "cover.json").read_bytes())
    eps = Q(1, panel["divisions"])
    measured = [a * eps for a in panel["coefficient_divisions"]]
    assert all(abs(k[i] - a) <= eps < a for i, a in enumerate(measured))
    chains = []
    for tag in (3, 5, 4, 1):
        bounds = {}
        reached = {tag: [tag]}
        for r in rows:
            d = r["distance"]
            for i, t in dist.items():
                if t != d:
                    continue
                if d == 1:
                    v = -gram[0][i] * (100 * (tag == i) - 51)
                    bounds[i] = (v, v)
                else:
                    lo = hi = Q(0)
                    for h, w in gram[i].items():
                        if dist[h] != d - 1:
                            continue
                        vals = [
                            -w * v * (measured[h] + e)
                            for v in bounds[h]
                            for e in (-eps, eps)
                        ]
                        lo += min(vals)
                        hi += max(vals)
                    bounds[i] = (lo, hi)
                    parents = [h for h in gram[i] if dist[h] == d - 1 and h in reached]
                    if lo > 0 and parents:
                        reached[i] = reached[min(parents)] + [i]
            i = next(i for j, i, _ in r["pivots"] if j == tag)
            assert bounds[i][0] > 0, (tag, d, i, bounds[i])
        chain = reached[min(i for i in reached if dist[i] == len(rows))]
        chains.append(
            dict(
                tag=tag,
                chain=chain,
                min_margin=str(min(bounds[i][0] / 100 for i in chain)),
            )
        )
    assert len({i for row in chains for i in row["chain"]}) == 4 * len(rows)
    return dict(
        chains=chains,
        min_diagonal="51/100",
        pilot_sha256=sha256((pilot.HERE / "cover.json").read_bytes()).hexdigest(),
    )


def record(data):
    src, cols, n, depth, gram, _, graph, _, _ = data
    k, log = single.observation(data)
    dist = nx.single_source_shortest_path_length(
        nx.Graph((i, j) for i, r in enumerate(gram) for j, w in r.items() if w < 0), 0
    )
    assert all(depth[i] <= d for i, d in dist.items())
    layers = [sorted(i for i, t in dist.items() if d == t) for d in range(1, 13)]
    assert layers[0] == [1, 3, 4, 5]
    marks, readings = {}, {}
    for j in layers[0]:
        marks[str(j)], x = kick(cols, graph, j, 0)
        readings[j] = response(cols, n, layers, x)
    winding = cover.patch.trial(graph, cover.patch.ring(cols[0]))
    x = {(u, v): w for u, v, w in winding["flux"]}
    total = response(cols, n, layers, x)
    weights = {}
    digest = sha256()
    rows = []
    for d, group in enumerate(layers, 1):
        for i in group:
            row = {}
            for j in layers[0]:
                v = (
                    Q(i == j)
                    if d == 1
                    else sum(
                        -w * k[h] * readings[j][h]
                        for h, w in gram[i].items()
                        if dist[h] == d - 1
                    )
                )
                assert v == readings[j][i] and v >= 0
                if v:
                    row[j] = -gram[0][j] * v
            assert sum(row.values()) == total[i] > 0
            weights[i] = row
            digest.update(
                f"{i} {total[i]} {' '.join(str(readings[j][i]) for j in layers[0])}\n".encode()
            )
        rows.append(
            dict(
                distance=d,
                rims=len(group),
                pivots=triangular(group, weights),
                min_nonzero=str(min(readings[j][i] for i in group for j in weights[i])),
            )
        )
    pair = []
    for group in (layers[0], layers[4]):
        red = [i for i in group if total[i] == 2 * readings[3][i]]
        blue = [i for i in group if readings[4][i]]
        assert all((weights[i].keys() == {3}) == (i in red) for i in group)
        pair.append(
            dict(
                red_only=red,
                blue_possible=blue,
                red_counts=census(k, red),
                blue_counts=census(k, blue),
            )
        )
    assert pair[0]["red_counts"] == pair[0]["blue_counts"] == [["1/18", 1]]
    assert pair[1]["red_counts"] == [["1/18", 4], ["1/9", 8]]
    assert pair[1]["blue_counts"] == [["1/18", 2], ["1/9", 8]]
    return dict(
        release=src["release"],
        manifests=src["manifests_sha256"],
        ports_sha256=src["ports_sha256"],
        pilot_sha256=log["means_sha256"],
        marks=marks,
        winding=winding,
        readout_sha256=digest.hexdigest(),
        groups=rows,
        dominance=margins(gram, dist, rows, k),
        equal_tags=pair,
        local=pulse_check(cols, graph, n, layers, gram, k),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", type=Path)
    print(json.dumps(record(pilot.geometry(ap.parse_args().mounted)), indent=2))
