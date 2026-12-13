"""Release the earlier central star with the full Level 1 gateway graph active."""

from collections import Counter
from itertools import combinations
import json
from math import exp, factorial, sinh

import networkx as nx
import numpy as np
from scipy.sparse import coo_matrix, diags

from ...source import RUNS, SEED, check_chart, native_inputs
from .box import DEN, G, cli, receipt


def graph(mounted=False):
    header = check_chart(mounted)
    row = next(
        r
        for r in json.loads((RUNS / "manifest.json").read_bytes())["runs"]
        if r["level"] == 1 and r["seed"] == SEED
    )
    with np.load(RUNS / row["archive"], allow_pickle=False) as data:
        ports, _ = native_inputs(
            data["neighbors"], data["reverse"], data["primary_rows"]
        )
    net = nx.Graph((i, j) for i, p in enumerate(ports) for _, j in p)
    assert (len(net), net.number_of_edges()) == (80, 105)
    return header, net


def routes(net):
    links = {i: {} for i in net}
    for k, (i, j) in enumerate(net.edges):
        links[i][j] = (k, 1)
        links[j][i] = (k, -1)
    return links


def star(net, centre):
    leaves = tuple(sorted(net[centre]))
    assert len(leaves) == 3
    flux = bytes(128 + int(j == centre) - int(i == centre) for i, j in net.edges)
    return (centre, *leaves, flux)


def steps(w, links):
    f = w[-1]
    for i, a in enumerate(w[:4]):
        for b, (k, d) in links[a].items():
            if b in w[:4]:
                continue
            nxt = f[:k] + bytes([f[k] - d * (-3 if i == 0 else 1)]) + f[k + 1 :]
            if i == 0:
                yield (b, *w[1:4], nxt), 1
            else:
                cols = sorted((b, *(w[t] for t in range(1, 4) if i != t)))
                yield (w[0], *cols, nxt), (-1) ** ((cols.index(b) + 1 + i) % 2)


def compress(net, centre, radius):
    links = routes(net)
    start = star(net, centre)
    words = [start]
    index = {start: 0}
    ranks = [0]
    degrees = []
    rows, cols, signs = [], [], []
    for i, w in enumerate(words):
        deg = 0
        for s, sign in steps(w, links):
            deg += 1
            if s not in index:
                if ranks[i] == radius:
                    continue
                index[s] = len(words)
                words.append(s)
                ranks.append(ranks[i] + 1)
            rows.append(i)
            cols.append(index[s])
            signs.append(sign)
        degrees.append(deg)
    n = len(words)
    a = coo_matrix((np.array(signs, dtype=float), (rows, cols)), shape=(n, n)).tocsr()
    assert (a - a.T).nnz == 0
    r = np.array(ranks)
    d = np.array([sum((x - 128) ** 2 for x in w[-1]) for w in words]) / DEN
    return words, r, G * (diags(degrees, dtype=float) - a), d


def evolve(k, d, r, diam, home):
    # Centred Taylor propagation. Bound the time integral of the norm of
    # the outermost layer from the same coefficients on every subinterval.
    shift = (24 * G + float(d.max())) / 2
    h = k + diags(d - shift)
    dt = 1 / 8
    degree = 28
    x = dt * shift
    remainder = x ** (degree + 1) / factorial(degree + 1) / (1 - x / (degree + 2))
    assert remainder < 1e-18
    z = np.zeros(len(r), complex)
    z[0] = 1
    integral = 0.0
    boundary = r == r.max()
    result = []
    for step in range(1, 17):
        term = z
        end = z.copy()
        norm = np.linalg.norm(term[boundary])
        for j in range(1, degree + 1):
            term = (-1j * dt / j) * (h @ term)
            end += term
            norm += np.linalg.norm(term[boundary]) / (j + 1)
        integral += dt * (norm + 2 * step * remainder)
        z = end
        if step in (4, 8, 12, 16):
            p = abs(z) ** 2
            assert abs(p.sum() - 1) < 1e-11
            assert abs(np.vdot(z, h @ z).real + shift - (k[0, 0] + d[0])) < 1e-10
            result.append(
                dict(
                    stop=dt * step,
                    probability_error=float(12 * G * integral + 2 * step * remainder),
                    original=float(p[0]),
                    same_occupancy=float(p[home].sum()),
                    diameter_cdf=[float(p[diam <= j].sum()) for j in range(2, 9)],
                    mean_diameter=float(p @ diam),
                )
            )
    return result


def sharp():
    # One vacancy can be gained at either end. Conjugation by exp(a s)
    # bounds norm growth by 4 g sinh(a). Use fixed a=1/2.
    return [
        dict(stop=t, outside_96=min(1.0, exp(-93 + 8 * G * t * sinh(0.5))))
        for t in (4, 16, 24, 32, 64)
    ]


def collider(net):
    """Settle the same sphere with the Collider before replaying the variant."""
    from pathlib import Path
    from subprocess import check_output

    exporter = (
        Path(__file__).resolve().parents[6]
        / "large-defect-collider/science/sphere_light/export_wiring.mjs"
    )
    s = json.loads(check_output(["node", str(exporter), f"1:{SEED}"]))
    directed = {(i // 3, j) for i, j in enumerate(s["peers"]) if s["enrolled"][i]}
    assert directed == {pair for a, b in net.edges for pair in ((a, b), (b, a))}
    live = nx.Graph()
    live.add_nodes_from(range(s["owners"]))
    live.add_edges_from(sorted(directed))
    return live


def run(mounted=False, radius=11):
    header, net = graph(mounted)
    if mounted:
        net = collider(net)
    links = routes(net)
    degrees = Counter()
    for i in net:
        if net.degree(i) == 3:
            w = star(net, i)
            degrees[len(list(steps(w, links)))] += 1
    words, r, k, d = compress(net, 0, radius)
    lengths = dict(nx.all_pairs_shortest_path_length(net))
    diam = np.array(
        [max(lengths[i][j] for i, j in combinations(w[:4], 2)) for w in words]
    )
    home = np.array([set(w[:4]) == set(words[0][:4]) for w in words])
    return dict(
        level1=header,
        star_outward_moves={str(j): degrees[j] for j in sorted(degrees)},
        diameter=nx.diameter(net),
        sizes=np.bincount(r).tolist(),
        electric=evolve(k, d, r, diam, home),
        blank_price=evolve(k, np.zeros_like(d), r, diam, home),
        path=receipt(mounted, 0, 456),
        sharp=sharp(),
    )


if __name__ == "__main__":
    cli(run, __file__)
