"""Measure a one-dimensional channel of c2 charts with two extended merged faces."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import pi, sqrt

import networkx as nx
import numpy as np
from scipy.linalg import eigvalsh_tridiagonal
from scipy.integrate import quad

from ....receipts import matches
from ....row_29.forced_step.forced_step import archive, sphere_chart, SEED
from .common import HERE


def source(level):
    """Cut a dual forest to make one connected face per belt or end cap."""
    g, r, _ = archive(level)
    ring = 2**level
    full = sphere_chart("All", "control", g, r, np.ones_like(g, bool))
    dual = nx.Graph()
    for i, sides in enumerate(full.sides):
        a, b = (j for j, sign in sides)
        dual.add_edge(a, b, bond=i)
    assert len(dual.edges) == len(full.seams)
    pole = min(a for a in dual if dual.degree(a) == 5)
    depths = nx.single_source_shortest_path_length(dual, pole)
    sets = [{i for i, d in depths.items() if d == k} for k in range(3 * ring + 1)]
    assert sum(map(len, sets)) == len(depths)
    shells = [
        set.union(*sets[: ring + 1]),
        *sets[ring + 1 : 2 * ring],
        set.union(*sets[2 * ring :]),
    ]
    core = []
    for region in shells:
        visits = list(
            nx.bfs_edges(dual.subgraph(region), min(region), sort_neighbors=sorted)
        )
        assert len(visits) + 1 == len(region)
        core.extend(dual[a][b]["bond"] for a, b in visits)
    joins = []
    for left, right in zip(shells[:-1], shells[1:], strict=True):
        ids = sorted(dual[a][b]["bond"] for a in left for b in dual[a] if b in right)
        assert len(ids) == 10 * ring
        joins.append(ids[0])

    def merged(left, right, read=False):
        assert 0 <= left < right <= ring
        mask = np.ones_like(g, bool)
        for i in [*core, *joins[:left], *joins[right:]]:
            a, b = full.seams[i]
            mask[a, g[a] == b] = False
            mask[b, g[b] == a] = False
        ch = sphere_chart("Belts", "commissioned", g, r, mask)
        R = right - left
        assert len(ch.owners) == len(g) and ch.faces == R + 1
        # The first and last transverse contacts register the distance.
        pairs = [full.seams[j] for j in joins[left:right]]
        ids = [ch.index[p] for p in pairs]
        edges = [set(v for v, _ in ch.sides[j]) for j in ids]
        if R == 1:
            order = sorted(
                edges[0], key=lambda i: ch.areas[i], reverse=left > ring - right
            )
        else:
            order = [next(iter(edges[0] - edges[1]))]
            for pair in edges:
                order.append(next(iter(pair - {order[-1]})))
        assert len(set(order)) == R + 1
        C = np.zeros((len(ch.seams), R + 1), int)
        for j, k in enumerate(order):
            for i, sign in ch.curl[k].items():
                C[i, j] = sign
        A = np.array([float(ch.areas[k]) for k in order])
        assert np.allclose(A, 5 * ring * weights(ring, left, right))
        path = np.diff(np.eye(R + 1), axis=0)
        assert np.array_equal(C.T @ C, 10 * ring * (path.T @ path))
        # Raw transfer. The two possible branch records differ by a
        # unit circulation of the first cap on the prepared chart.
        measurement = {}
        if read:
            e = C[:, 0].astype(float)
            b = np.zeros(len(A))
            trace = []
            for j in range(R):
                trace.append(float(e[ids[-1]]))
                b -= C.T @ e / A / 3
                e += C @ b / 3
            known = Fraction(2, 9) ** (R - 1)
            assert (
                np.count_nonzero(trace[:-1]) == 0
                and abs(abs(trace[-1]) / float(known) - 1) < 1e-10
            )
            graph = nx.Graph(ch.seams)
            # A diameter witness gives every listener at least R-1 records.
            horizon = max(nx.single_source_shortest_path_length(graph, 0).values()) // 2
            assert horizon >= R - 1
            # Control. The launch with reversed circulation reverses the sign.
            v = -np.eye(R + 1)[:, 0]
            prior = v
            for j in range(R):
                assert abs(C[ids[-1]] @ v + trace[j]) < 1e-12
                v, prior = 2 * v - prior - C.T @ (C @ v) / A / 9, v
            measurement = dict(
                source=pairs[0],
                tap=pairs[-1],
                first=R - 1,
                magnitude=str(known),
                min_horizon=horizon,
                enrollment_sha256=sha256(mask.astype(np.uint8).tobytes()).hexdigest(),
            )
        x = C / np.sqrt(A)
        lam = np.linalg.eigvalsh(x.T @ x)
        assert abs(lam[0]) < 1e-11 and min(lam[1:]) > 1e-10
        energy = sum(np.sqrt(lam[1:] * (1 - lam[1:] / 36))) / 2
        return energy, measurement

    return merged


def weights(K, left, right):
    return np.r_[K / 2 + 0.5 + left, np.ones(right - left - 1), K / 2 + 0.5 + K - right]


def comparison(K, R, merged=None):
    # Two independently movable end constraints. Each is the removal
    # of a single seam between neighboring merged faces.
    a = (K - R) // 2
    b = a + R
    prices = []
    clicked = None
    for left, right in ((a, b), (a - 1, b), (a, b + 1), (a - 1, b + 1)):
        w = weights(K, left, right)
        diag = np.r_[2, np.full(len(w) - 2, 4), 2] / w
        offdiag = -2 / np.sqrt(w[1:] * w[:-1])
        lam = eigvalsh_tridiagonal(diag, offdiag)[1:]
        value = np.sum(np.sqrt(lam * (1 - lam / 36))) / 2
        if merged is not None:
            test, emit = merged(left, right, len(prices) == 0)
            assert abs(value - test) < 1e-10
            if emit:
                clicked = emit
        prices.append(value)
    contrast = prices[0] + prices[3] - prices[1] - prices[2]
    assert contrast < 0
    scale = 2 / (R * (R + 1) * (R + 2))
    out = dict(
        length=R,
        contrast=round(float(contrast), 12),
        apparent_coefficient=round(float(-contrast / scale), 9),
    )
    if merged is not None:
        out.update(closed=clicked, energies=np.array(prices).round(11).tolist())
    return out


def mode(k):
    w = 8 * np.sin(k / 2) ** 2
    return np.sqrt(w * (1 - w / 36)) / 2


def heavy(R):
    # Subtract the infinite-length density and the isolated end terms.
    bulk = quad(mode, 0, pi, epsabs=1e-13)[0] / pi

    def residual(n):
        return np.sum(mode(pi * np.arange(1, n) / n)) - bulk * n + mode(pi) / 2

    e = residual(R)
    gain = residual(R + 1) - e
    assert e < 0 and gain > 0
    return dict(
        length=R,
        excess=round(float(e), 12),
        coefficient=round(float(-e * R), 10),
        gain=round(float(gain), 12),
        scaled_gain=round(float(gain * R * (R + 1)), 8),
    )


def run():
    manifest = (HERE.parents[3] / "runs/manifest.json").read_bytes()
    data = json.loads(manifest)
    levels = {}
    for level in (2, 3, 4):
        k = 2**level
        reader = source(level)
        files = next(
            r for r in data["runs"] if r["level"] == level and r["seed"] == SEED
        )
        levels[str(level)] = dict(
            width=k,
            archive_sha256=files["archive_sha256"],
            observations=[comparison(k, d, reader) for d in range(2, k, 2)],
        )
    predicted = pi * sqrt(2) / 24
    series = [heavy(r) for r in (4, 8, 16, 32, 64, 128, 256)]
    assert abs(series[-1]["scaled_gain"] / predicted - 1) < 2e-5
    return dict(
        release=data["release"],
        manifest_sha256=sha256(manifest).hexdigest(),
        seed=SEED,
        levels=levels,
        continued=[
            dict(width=k, same_gap=comparison(k, 4)) for k in (32, 128, 1024, 2**18)
        ],
        heavy_ends=series,
        predicted=round(predicted, 11),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    result = run()
    if args.verify:
        assert matches(HERE / "channel.json", result)
        print("Verified the connected belts, optical ranges and varying cap responses.")
    else:
        print(json.dumps(result, indent=2))
