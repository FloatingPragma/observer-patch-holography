"""A positive sharp release with a gap against the first dissociating booking."""

from collections import Counter
from itertools import product, pairwise
from pathlib import Path
import json
import sys

import networkx as nx
import numpy as np

from .....electric import CHARGE_THIRDS as Q, repair_terms, swap_term
from ....row_04.equal_visit import acquire
from ....row_12.production_current.measure import colour_arms
from ...released_field.complete_sphere import Meter
from ...unconditional_breakup.branches import kernel

HERE = Path(__file__).resolve().parent
GROUPS = ((30, 31, 69), (49, 46, 51), (71, 34, 68))
TIPS = tuple(x for _, a, b in GROUPS for x in (a, b))
CORE = set(sum(GROUPS, ()))
P = 39
PARK = ((69, 30), (31, 37), (46, 38))
BIRTH = ((69, 71), (36, 39))


def prepare(g, D, edges, m, e):
    h = g.subgraph(set(g) - {71, P})

    def transpose(i, j):
        path = min(nx.all_shortest_paths(h, i, j))
        swaps = list(pairwise(path))
        return swaps + swaps[-2::-1]

    before = sum((transpose(i, j) for i, j in PARK), [])
    after = before[::-1] + transpose(36, 49)

    def apply(x, f, i, j, term):
        x[i], x[j] = term.left, term.right
        k = edges.index(tuple(sorted((i, j))))
        f[k] += (1 if i < j else -1) * m.den * term.flux

    def book(x, f, word):
        peak = f @ f
        for i, j in word:
            apply(x, f, i, j, swap_term(x[i], x[j]))
            peak = max(peak, f @ f)
        return peak

    pattern = Counter()
    colours = colour_arms()[0]
    accepted = {}
    peaks = {}
    for w, sgn in colours.items():
        x = [0] * 80
        x[71] = x[P] = 6
        for a, b in zip(TIPS, w, strict=True):
            x[a] = b
        f = e.copy()
        peak = book(x, f, before)
        assert {(i, j) for i, j in edges if {x[i], x[j]} == {0, 6}} == set(BIRTH)
        for terms in product(*(repair_terms(x[i], x[j]) for i, j in BIRTH)):
            y, F = x.copy(), f.copy()
            amp = sgn
            for (i, j), t in zip(BIRTH, terms, strict=True):
                apply(y, F, i, j, t)
                amp *= int(2 * t.amplitude)
            assert abs(amp) == 1
            cost = max(peak, book(y, F, after))
            key = "".join("L" if y[i] == 5 else "U" for i in (71, P))
            peaks[key] = max(peaks.get(key, 0), cost)
            pattern[key] += 1
            assert np.array_equal(
                D @ F, np.array([Q[i] for i in y], dtype=object) * m.den
            )
            assert {a for a, b in enumerate(y) if b} == CORE | {P}
            assert tuple(y[i] for i in TIPS) == w
            if key == "LL":
                assert y[30] == y[49] == 4 and np.array_equal(e, F)
                accepted.setdefault(tuple(t.collar for t in terms), {})[w] = amp
    assert len(accepted) == 4 and all(u == colours for u in accepted.values())
    assert pattern == dict.fromkeys(["LL", "LU", "UL", "UU"], 192)
    return dict(
        before=before,
        after=after,
        birth=BIRTH,
        outputs=pattern,
        success="LL",
        probability="1/4",
        colour_words=len(colours),
        peak={s: round(v / (18 * m.den**2), 12) for s, v in peaks.items()},
    )


def explore(g, D):
    # Exploratory pilot only. Uppers enclosed by the other occupied holders.
    d = nx.floyd_warshall_numpy(g, nodelist=range(80)).astype(int)
    t = np.array(
        sorted(
            {tuple(sorted((u, v, w))) for u in g for v in g[u] for w in g[u] if v < w}
        )
    )
    gap = d[t[:, None, :, None], t[None, :, None, :]].min((2, 3))
    a, b, c = gap[:, :, None], gap[:, None, :], gap[None, :, :]
    i, j, k = np.where(
        ((a == 1).astype(int) + (b == 1) + (c == 1) >= 2) & (a * b * c > 0)
    )
    blocks = t[np.stack([i, j, k], axis=1)[i < j]].reshape(-1, 9)
    degrees = (d == 1).sum(axis=1)
    exterior = (d[blocks[:, :, None], blocks[:, None, :]] == 1).sum(axis=2) != degrees[
        blocks
    ]
    response = np.linalg.pinv(D @ D.T) @ D
    count = 0
    best = -1e9
    for i, j, k in product(range(3), range(3, 6), range(6, 9)):
        valid = blocks[~(exterior[:, i] | exterior[:, j])]
        r, probes = np.where(d[valid].min(axis=1) >= 2)
        for start in range(0, len(r), 2048):
            sub = valid[r[start : start + 2048]]
            p = probes[start : start + 2048]
            n = len(sub)
            values = np.zeros((n, 80))
            index = np.arange(n)
            values[index[:, None], sub] = 1
            values[index[:, None], sub[:, [i, j]]] = 0
            values[index, sub[:, k]] = values[index, p] = -3
            a = values @ D
            work = a * (a - 2 * (values @ response)) / 18
            margin = np.where(a != 0, work, 1e6).min(axis=1)
            best = max(best, float(margin.max()))
            count += n
    assert count == 3083736 and abs(best - 0.00822475774281) < 1e-11
    return count


def run(mounted=False, search=False):
    chart, c, _, div, _, sha = acquire.chart(1, mounted)
    g = nx.Graph(chart.seams)
    D = div.toarray().astype(int)
    if search:
        print("Pilot candidates", explore(g, D))
    m = Meter(g)
    assert kernel() == 36
    stocks = np.zeros(80, dtype=int)
    stocks[list(TIPS)] = 1
    stocks[[30, 49]] = 4
    stocks[[71, P]] = 5
    q = np.array([Q[i] for i in stocks], dtype=object)
    assert nx.is_connected(g.subgraph(CORE)) and all(
        nx.is_connected(g.subgraph(u)) for u in GROUPS
    )
    assert all(set(g[a]) & set(g[b]) == {u} for u, a, b in GROUPS[:2])
    distance = nx.multi_source_dijkstra_path_length(g, CORE)[P]
    assert distance == 5
    assert [sum(q[list(x)]) for x in GROUPS] == [2, 2, -1] and q.sum() == 0
    H = m.exact
    potential = H @ q
    e = D.T @ potential
    assert np.array_equal(D @ e, q * m.den) and not (e @ c.toarray().astype(int)).any()
    initial = q @ potential
    assert e @ e == initial * m.den
    moves = []
    for i, (a, b) in enumerate(chart.seams):
        delta = swap_term(stocks[a], stocks[b]).flux
        if delta == 0:
            assert stocks[a] == stocks[b] == 0 or (a, b) == (34, 68)
            continue
        f = e.copy()
        f[i] += delta * m.den
        gap = (f @ f - e @ e) // m.den
        assert gap == delta * (2 * e[i] + delta * m.den) > 0
        moves.append([str(gap), a, b, int(delta)])
    moves.sort(key=lambda row: int(row[0]))
    assert len(moves) == 18 and moves[0][1:] == [34, 35, -1]
    new = (CORE - {34}) | {35}
    assert not nx.is_connected(g.subgraph(new))
    # Vacating the upper on the cheaper floor is a real zero-current loss.
    cheap = {10, 13, 15, 34, 35, 73, 14, 17, 32}
    assert nx.is_connected(g.subgraph(cheap))
    assert g.has_edge(34, 68) and swap_term(4, 0).flux == 0
    assert not nx.is_connected(g.subgraph((cheap - {34}) | {68}))
    out = dict(
        release=acquire.native.RELEASE,
        manifest_sha256=acquire.PINS[0],
        archive_sha256=sha,
        groups=GROUPS,
        probe=P,
        distance=distance,
        charge=[2, 2, -1],
        denominator=str(18 * m.den),
        numerator=str(initial),
        initial=initial / (18 * m.den),
        moves=moves,
        gap=int(moves[0][0]) / (18 * m.den),
        pilot_count=3083736,
        dissolved=[sorted(z) for z in nx.connected_components(g.subgraph(new))],
        preparation=prepare(g, D, chart.seams, m, e),
    )
    return json.loads(json.dumps(out))


if __name__ == "__main__":
    item = run("--archive" in sys.argv, "--search" in sys.argv)
    target = HERE / "result.json"
    if "--write" in sys.argv:
        target.write_text(json.dumps(item, indent=2) + "\n")
    assert item == json.loads(target.read_bytes())
    print(item["initial"], item["gap"], item["preparation"]["peak"])
