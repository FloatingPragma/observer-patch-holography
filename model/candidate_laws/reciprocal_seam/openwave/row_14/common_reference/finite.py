"""Read all dipole prices with the Collider on the complete Level 1 comparison."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
import subprocess

import networkx as nx

from ....electric import swap_term
from ...row_13.local_response import replay, study
from .camera import matrix
from .model import interval, mixed, moments, outer, words
from .network import require, resistance

UNIFORM = (1, 1, 1)
GRID = replay.GRID


def schedule(sites, path):
    """Select a sharp source, exchange the endpoints, then undo all exchanges."""
    x = sites.index(path[0])
    y = sites.index(path[-1])
    for k, (_, q) in enumerate(words(0, UNIFORM)):
        q = q + [0]
        if q[y] - q[x] == 1:
            break
    else:
        raise ValueError("no calibration")
    # Allow the path to cross any number of occupied positions.
    ports = [0] * 80
    colours = iter((1, 2, 2, 3, 3, 1))
    for j, i in enumerate(sites):
        ports[i] = next(colours) if q[j] == 1 else {0: 4, -3: 5}[q[j]]
    old = ports[:]
    flux = {}
    edges = list(zip(path, path[1:]))
    moves = edges + edges[:-1][::-1]

    def apply(sequence):
        for a, b in sequence:
            term = swap_term(ports[a], ports[b])
            ports[a], ports[b] = term.left, term.right
            ref = min(a, b), max(a, b)
            flux[ref] = flux.get(ref, 0) + (term.flux if a < b else -term.flux)

    apply(moves)
    u, v = path[0], path[-1]
    expected = old[:]
    expected[u], expected[v] = old[v], old[u]
    require(
        ports == expected
        and all(flux[min(i, j), max(i, j)] == (1 if i < j else -1) for i, j in edges),
        "unit pulse",
    )
    apply(moves[::-1])
    require(old == ports and not any(flux.values()), "undo on a calibration copy")
    return k


def pulses(g, sites, exact):
    """One matched-copy difference and the same oriented listening path."""
    jobs = []
    for i, j in combinations(sorted(sites), 2):
        # The exterior weak port has charge zero on the neutral source.
        if j == sites[-1]:
            i, j = j, i
        path = nx.shortest_path(g, i, j)
        jobs.append(dict(send=path, listen=path, word=schedule(sites, path)))
    # Two transfers with identical endpoints by different routes give a loop.
    loop = [37, 78, 79, 77, 38, 39, 37]
    k = schedule(sites, loop[:2])
    require(k == schedule(sites, loop[1:][::-1]), "matched word")
    jobs.append(dict(send=loop, listen=loop, word=k))
    require(
        sha256(replay.ENGINE.read_bytes()).hexdigest() == replay.EXPECTED,
        "Collider hash",
    )
    packet = dict(jobs=jobs, width=24, times=10)
    result = json.loads(
        subprocess.check_output(
            ["node", replay.HERE / "listen.mjs", replay.ENGINE],
            input=json.dumps(packet).encode(),
        )
    )
    require(sorted(result["edges"]) == sorted(map(list, g.edges)), "same chart")
    reads = []
    R = {}
    for job, item in zip(jobs, result["reads"], strict=True):
        path = job["send"]
        pair = tuple(sorted((path[0], path[-1])))
        d = len(path) - 1
        require(item["opening"][0] == d * GRID, "opening pulse")
        score = F(item["weighted"], GRID)
        target = exact.get(pair, F())
        bias = 2 * d * F(1, 4) ** 10 + F(2, GRID)
        require(abs(score - target) < bias, "clock")
        reads.append(
            dict(
                path=path,
                word=job["word"],
                initial=d,
                weighted=item["weighted"],
                target=str(target),
                bias=str(bias),
            )
        )
        if pair[0] != pair[1]:
            R[pair] = score, bias
    require(set(R) == set(exact), "all pairs")
    return R, reads


def price(sites, R, launch):
    def read(i, j):
        return R[tuple(sorted((i, j)))]

    table = {(i, j): read(i, j) for i, j in combinations(sites, 2)}
    W, X = matrix(sites[:-1], sites[-1:], {p: x for p, (x, _) in table.items()})
    E, Y = matrix(sites[:-1], sites[-1:], {p: y for p, (_, y) in table.items()})
    mu, (N, P) = moments(UNIFORM)

    def bounds(x, y):
        return interval((x - y, x + y))

    out = []
    for i, M in enumerate([N, P]):
        value = mixed(M, W)
        err = -mixed(abs(M), E)
        term = outer(mu[i], X[sites[-1]]) if i else F()
        terr = outer(mu[i], Y[sites[-1]]) if i else F()
        measured = next(r for r in launch if r["charge"] == i and r["layout"] == sites)
        grad = F(measured["minimum_gradient"])
        rad = F(measured["released_work"]) - grad
        require(
            0 <= rad <= F(measured["uniform_residual_upper"]) ** 2 / 18,
            "released energy",
        )
        require(abs(value + term - grad) <= err + terr, "reconstruction")
        out.append(
            dict(
                interaction=bounds(value, err),
                companion=bounds(term, terr),
                whole=bounds(value + term, err + terr),
                gradient=str(grad),
                radiation=interval((rad, rad)),
            )
        )
    contrast = mixed(N - P, W)
    tol = -mixed(abs(N - P), E)
    require(contrast > tol, "resolved sign")
    return dict(sites=sites, neutral_positive=out, contrast=bounds(contrast, tol))


def level1():
    data, g = study.source()
    m = study.Meter(g)
    study.chart_bound(g, m)
    raw = study.LAUNCH.read_bytes()
    digest = sha256(raw).hexdigest()
    require(digest == data["inputs"]["uniform_release/readings.json"], "launch hash")
    launch = json.loads(raw)["outcomes"]
    layouts = [r["layout"] for r in launch if not r["charge"]]
    sites = layouts[0]
    require(len(layouts) == 2 and set(sites) == set(layouts[1]), "two releases")
    exact = resistance(g, sorted(sites))
    for (i, j), r in exact.items():
        G = m.exact
        require(r == F(G[i, i] + G[j, j] - 2 * G[i, j], m.den), "independent inverse")
    rates, reads = pulses(g, sites, exact)
    return dict(
        manifest_sha256=study.MANIFEST,
        launch_sha256=digest,
        engine_sha256=replay.EXPECTED,
        weighted_scale=GRID,
        window=[24, 10],
        readings=reads,
        layouts=[price(group, rates, launch) for group in layouts],
    )
