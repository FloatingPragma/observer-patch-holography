"""Repair and motion on the Level 202 trees. Pure cut replacement is a trial."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from math import pi, sin, sqrt

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ....reciprocal_seam.electric import CHARGE_THIRDS, repair_terms
from ....reciprocal_seam.openwave.row_14.camera_release import measure as camera
from ..colour.unrestricted import swap

G = pi / 4
RATE = F(2, 9)
PIN = "65cb23cf38f6c7ad50a497b4b84a5dc16a1652e1a1bb845441c299422909d375"


def sources():
    raw = (camera.HERE / "record.json").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    record = json.loads(raw)
    owners = camera.camera.load_camera()
    assert record["manifest_sha256"] == camera.camera.EXPECTED_MANIFEST
    graph = camera.inventory(owners)
    for layout in record["layouts"]:
        sites = layout["sites"] + [layout["probe"]]
        tree = nx.relabel_nodes(
            graph.subgraph(sites), dict(zip(sites, range(10), strict=True))
        )
        assert nx.is_tree(tree)
        cuts = {
            tuple(sorted((a, b))): {b} | nx.descendants(nx.bfs_tree(tree, 9), b)
            for a, b in nx.bfs_edges(tree, 9)
        }
        q = [owners[v].incoming for v in sites]
        assert q == [-3, 1, 1, 0, 1, 1, -3, 1, 1, 0]
        for i, j in [(0, 9), (6, 3)]:
            o = owners[sites[i]]
            assert o.material[0] == 2 and o.peers[o.material[-1]] == sites[j]
            assert owners[sites[j]].material[0] == 0
        yield cuts, q


def repair(cuts, q):
    # On these two links, both child regions include the double.
    out = {}
    for i, j in [(0, 9), (6, 3)]:
        region = cuts[tuple(sorted((i, j)))]
        assert i in region and j not in region
        E = sum(q[k] for k in region)
        Y = sum({1: 2, 0: 0, -3: -6}[q[k]] for k in region)
        terms = repair_terms(6, 0, E)
        assert sum(F(t.amplitude) ** 2 for t in terms) == 1
        for t in terms:
            assert (t.left, t.right) in [(4, 5), (5, 4)]
            assert t.flux == E + CHARGE_THIRDS[t.left] + 3
            assert any(
                s.collar == t.collar
                and s.left == t.right
                and s.amplitude == -t.amplitude
                for s in terms
            )
        work = sum(F(t.amplitude) ** 2 * (t.flux**2 - E**2) for t in terms) / 18
        change = F(3, 4) + F((Y + 3) ** 2 - Y**2, 60)
        out[f"{i}-{j}"] = dict(
            E=E,
            Y=Y,
            electric=str(work),
            cut=str(change),
            replacement=str(6 * RATE * change),
        )
    return out


def matrices(cuts):
    # Restrict only to the orbit of the determinant under cut prices and
    # exchanges, by closing its span under ALL transpositions on six colours.
    ids = (1, 2, 4, 5, 7, 8)
    ray = camera.camera.singlet(((0, 1), (2, 3), (4, 5)))
    x = np.array([ray.get(w, 0) for w in product((1, 2, 3), repeat=6)], float)
    assert x @ x == 48
    x /= sqrt(48)
    full = {e: swap(ids.index(e[0]), ids.index(e[1])) for e in combinations(ids, 2)}
    basis = [x]
    for b in basis:
        for p in full.values():
            v = p @ b
            for u in basis:
                v -= u * (u @ v)
            if np.linalg.norm(v) > 1e-10:
                basis.append(v / np.linalg.norm(v))
    b = np.stack(basis, axis=1)
    assert b.shape == (729, 5)
    identity = np.eye(5)
    signs = {e: b.T @ (p @ b) for e, p in full.items()}
    for e, p in full.items():
        assert np.linalg.norm(p @ b - b @ signs[e]) < 1e-12
    costs = {}
    for e, region in cuts.items():
        group = sorted(set(ids) & region)
        costs[e] = 4 * len(group) / 3 * identity + sum(
            signs[f] - identity / 3 for f in combinations(group, 2)
        )
    return b.T @ x, signs, costs


def motion(cuts, rate):
    x, signs, costs = matrices(cuts)
    a, b, c = ((1, 2), (2, 4), (4, 5)) if (2, 4) in cuts else ((1, 2), (1, 5), (4, 5))
    for e, p in costs.items():
        for f, q in costs.items():
            assert np.linalg.norm(p @ q - q @ p) < 1e-12
            if f in signs and f != e:
                s = signs[f]
                assert np.linalg.norm(p @ s - s @ p) < 1e-12
    eye = np.eye(len(x))
    assert np.linalg.norm(costs[b] - 7 / 3 * eye - signs[a]) < 1e-12
    h = {e: float(rate) * sum(costs.values()) + G * (eye - signs[e]) for e in (a, b, c)}
    u = {e: expm(-1j * m) for e, m in h.items()}

    def mean(y, m):
        return float((y.conj() @ m @ y).real)

    y = u[b] @ x
    r = float(rate)
    w = sqrt(G**2 + G * r + r**2)
    for n in (1, 2):
        z = np.linalg.matrix_power(u[b], n) @ x
        delta = mean(z, costs[b]) - mean(x, costs[b])
        assert abs(delta - (G * sin(n * w) / w) ** 2) < 1e-12
        assert abs(r * delta - G * (mean(z, signs[b]) - mean(x, signs[b]))) < 1e-12

    def cycle(e):
        # B -> e -> B, reading just before the first and last B.
        z = u[e] @ y
        step1 = 6 * mean(y, h[e] - h[b])
        step2 = 6 * mean(z, h[b] - h[e])
        drift = 6 * (mean(z, h[b]) - mean(x, h[b]))
        assert abs(drift - step1 - step2) < 1e-12
        return dict(switches=[step1, step2], net=drift)

    return dict(
        rate=r,
        cut_rise=mean(y, costs[b]) - mean(x, costs[b]),
        cross_sign=mean(y, signs[b]),
        BA=cycle(a),
        BC=cycle(c),
    )


def run():
    return [
        dict(repair=repair(cuts, q), motion=[motion(cuts, r) for r in (0, RATE, G)])
        for cuts, q in sources()
    ]


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
