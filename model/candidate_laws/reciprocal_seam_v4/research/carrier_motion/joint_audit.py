"""Independent check using the simplex moments and ordered vacuum products.

Rebuild the free field in the forward direction. Fit quadrature nodes to
the scalar crossing and return measures separately. No Bessel functions,
fitted response template or trajectory from the joint simulator is used.
"""

import json
from functools import cache
from itertools import pairwise, product
from math import exp, pi, sqrt
from math import factorial as fac

import networkx as nx
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix

from . import joint_score as score
from .registration import HERE, digest

G = pi / 4
CHI = 1 / 108
THETA = 1 / 8


@cache
def simplex(cross, degree=4):
    # Integrate the volumes of alternating intervals with fixed dwell
    # fraction x at the second site. Remove the no-jump atom on returns.
    def moment(m):
        return sum(
            (-1) ** k
            * G ** (2 * k + (1 if cross else 2))
            * fac(k + m)
            / (fac(k) * fac(2 * k + m + (1 if cross else 2)))
            for k in range(15)
        )

    h = np.array([moment(i) for i in range(2 * degree)])
    ix = np.add.outer(np.arange(degree), np.arange(degree))
    nodes = eigh(h[ix + 1], h[ix], eigvals_only=True)
    weights = np.linalg.solve(np.vander(nodes, degree, increasing=True).T, h[:degree])
    assert 0 < nodes[0] < nodes[-1] < 1 and min(weights) > 0
    assert max(abs(weights @ nodes**i - h[i]) for i in range(2 * degree)) < 1e-12
    if cross:
        return nodes, 1j * weights
    return np.r_[0, nodes], np.r_[1, -weights]


def survey(extra=()):
    chart, station = [
        json.loads((HERE / name).read_bytes())
        for name in ("phase_chart.json", "compass_source.json")
    ]
    assert chart["compass_sha256"] == digest(HERE / "compass_source.json")
    cfg = chart["support"]
    names = station["names"]
    edges = [r[0] for r in cfg["links"]]
    faces, field = np.array(cfg["areas"]), cfg["field"]
    ne, nf = len(field), len(faces)
    lookup = {}
    c = np.zeros((ne, nf))
    for i, (a, _, b, _, x, y) in enumerate(field):
        lookup[a, b] = i, 1
        lookup[b, a] = i, -1
        c[i, x] += 1
        if y >= 0:
            c[i, y] -= 1
    taps = np.zeros((len(edges), ne))
    graph = nx.Graph()
    for j, (a, b) in enumerate(edges):
        graph.add_edge(a, b)
        i, s = lookup[names[a], names[b]]
        taps[j, i] = s
    background = np.zeros(ne)
    for sink, leaves in [
        (1549354374, (names["H"], 1549365833, 1549354380)),
        (1549354381, (1549354378, 1549354373, 1549354383)),
        (1549365885, (1549365877, 1549365882, 1549365887)),
    ]:
        for start in leaves:
            if (start, sink) in lookup:
                loc, sign = lookup[start, sink]
                background[loc] = sign

    for start, end in extra:
        loc, sign = lookup[start, end]
        background[loc] += sign

    def relative(u, v):
        d = np.zeros(ne)
        for a, b in pairwise(nx.shortest_path(graph, u, v)):
            i, s = lookup[names[b], names[a]]
            d[i] = s
        return d

    launches = "PV"
    base = np.column_stack([background + relative("H", s) for s in launches])
    # Each column is one propagated initial condition. Quadratures and
    # classical initial conditions go through the same two shear updates.
    e = np.column_stack((3 * c, base)).astype(complex)
    c = csr_matrix(c)
    phi = np.column_stack((3j * np.eye(nf), np.zeros((nf, len(launches)))))
    field = []
    for _ in range(6):
        field.append(taps @ e)
        phi -= (c.T @ e) / 3
        e += c @ (phi / (3 * faces[:, None]))
    survey = np.array(field)
    modes = survey[:, :, :nf]
    means = {a: survey[:, :, nf + i].real for i, a in enumerate(launches)}
    return graph, edges, modes, means, {a: taps @ relative("H", a) for a in graph}


def integral(survey, tag, order, lenses=("PW", "WY"), *, occupation_rule=None):
    graph, edges, modes, means, shifts = survey
    start, end = tag
    # Expand only whole-interval branches by visiting every legal choice.
    queue = [[start]]
    for group in order:
        for i in list(queue):
            for edge in group:
                if i[-1] in edge:
                    queue.append([*i, edge.replace(i[-1], "")])
            i.append(i[-1])
    (route,) = [row for row in queue if row[-1] == end]
    assert nx.is_tree(graph)
    mean = means[start]
    drives = []
    prices = []
    selectors = []
    limit = 0
    for t, group in enumerate(order):
        a, b = route[t : t + 2]
        (y,) = [e.replace(a, "") for e in group if a in e] or [a]
        if a == y:
            selectors.append(([0.0], [1.0]))
        else:
            selectors.append((occupation_rule or simplex)(a != b))
        opts = []
        for at in (a, y):
            v = shifts[at] - shifts[start]
            opts.append((-2j * CHI * v @ modes[t], -CHI * v @ (2 * mean[t] + v)))
        limit += max(np.linalg.norm(u[0]) for u in opts)
        drives.extend(v[0] for v in opts)
        prices.extend(v[1] for v in opts)
    coordinates = np.array(list(product(*(s[0] for s in selectors))))
    weights = np.prod(np.array(list(product(*(s[1] for s in selectors)))), axis=1)
    lines = np.stack([1 - coordinates, coordinates], axis=-1).reshape(len(weights), -1)
    phases = lines @ np.array(prices)
    eyes = [edges.index(x) for x in lenses]
    output = (mean[-1] + shifts[end] - shifts[start])[eyes]
    result = []
    drives = np.array(drives)
    # Ordered vacuum product from left to right:
    # adjoint first through last, test displacement, last through first.
    # <prod W(d_j)> = exp(-sum |d|²/2 - sum_{j<k} d_j^* d_k).
    normmax = 0
    for coeff in THETA * np.array([[0, 0], [1, 0], [0, 1], [1, 1], [1, -1]]):
        lens = 1j * coeff @ modes[-1, eyes]
        normmax = max(normmax, np.linalg.norm(lens))
        vectors = np.vstack([-drives, lens, drives[::-1]])
        gram = vectors.conj() @ vectors.T
        half = -np.triu(gram, 1) - np.diag(np.diag(gram) / 2)
        test = lines[:, ::-1]
        a = (
            np.sum((lines @ half[:10, :10]) * lines, axis=1)
            + lines @ half[:10, 10]
            - 1j * phases
        )
        b = (
            np.sum((test @ half[11:, 11:]) * test, axis=1)
            + test @ half[10, 11:]
            + 1j * phases
        )
        if occupation_rule is not None:
            # With the zero insertion, differentiating an auxiliary
            # far-site price on the ket inserts its residence fraction.
            assert not coeff.any()
            rows = np.zeros(len(weights), complex)
            for first in range(0, len(weights), 128):
                span = slice(first, first + 128)
                kernel = lines[span] @ half[:10, 11:] @ test.T
                rows += weights * (
                    weights[span].conj() @ np.exp(kernel + a[span, None] + b)
                )
            return rows.sum(), rows @ coordinates, route, limit
        cross = lines @ half[:10, 11:] @ test.T
        total = (
            weights.conj()
            @ np.exp(
                cross + a[:, None] + b[None, :] + half[10, 10] + 1j * coeff @ output
            )
            @ weights
        )
        result.append(total)
    h, a, b, plus, minus = result
    cosine = (plus.real + minus.real) / 2
    sine = (minus.real - plus.real) / 2
    rows = []
    for x, y, z in [(a.real, b.real, cosine), (a.imag, b.imag, sine)]:
        rows.append(
            [1 - h.real]
            + [
                (h.real + i * x + j * y + i * j * z) / 4
                for i, j in product((1, -1), repeat=2)
            ]
        )
    return np.array(rows), (
        limit,
        normmax,
        np.max(abs(mean)),
        2 * CHI * np.max(np.linalg.norm(modes[:-1], axis=-1)),
        sum(len(q) > 1 for q, _ in selectors),
    )


def bound():
    r = 5
    peak = (
        G**2
        * (r + 0.5)
        * exp(
            2 * G * sqrt(r**2 + 0.25)
            + (0.1 * (3 + 1.25) + 5 / 108) * r
            + 0.5 * (0.1 * r) ** 2
        )
    )
    return 8 * (1 + G**2 / 2) ** 7 * peak * fac(6) ** 4 / (13 * fac(12) ** 2 * r**12)


def make():
    raw = json.loads(score.RAW.read_bytes())
    setup = survey()
    ceilings = []
    error = {}
    for n, trial in enumerate([*raw["hidden"], raw["reserve"]]):
        order = raw["opened"][n if n < len(raw["opened"]) else raw["registered"]]
        for tag, counts in trial["fields"].items():
            expected, limit = integral(setup, tag, order)
            ceilings.append(limit)
            err = abs(expected - np.asarray(counts) / score.TALLY).max()
            assert err < score.EPS
            error[str(n) + tag] = round(float(err), 11)
    upper = np.ceil(1e6 * np.max(ceilings, axis=0)) / 1e6
    assert np.all(upper <= np.array([1.5, 1.25, 2, 0.1, 4]))
    return {
        "input": digest(score.RAW),
        "manifest_sha256": raw["manifest_sha256"],
        "caps": upper.tolist(),
        "integration_bound": bound(),
        "max_bin_errors": error,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
