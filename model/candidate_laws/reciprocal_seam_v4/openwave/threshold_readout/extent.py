"""The charge response on nested Level 1 guides at a fixed sweep duration."""

from itertools import pairwise
import json
from math import pi

import networkx as nx
import numpy as np

from ... import source
from ...dynamics import Sector
from ...research.free_records.box import cli
from .induced import calibration
from . import extent_inverse

GUIDE = (4, 7, 6, 20, 78, 37, 39, 36, 74, 33, 13, 10)
FIXED = {0: -3, 1: -3, 2: -3, 3: 1}


def wiring(mounted=False):
    info = source.check_chart(mounted)
    runs = json.loads((source.RUNS / "manifest.json").read_bytes())
    run = next(q for q in runs["runs"] if q["level"] == 1 and q["seed"] == info["seed"])
    with np.load(source.RUNS / run["archive"]) as a:
        raw = a["primary_rows"]
        ports, _ = source.native_inputs(a["neighbors"], a["reverse"], raw)
    ranks = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    graph = {
        (i, int(j)): int(ranks[i, k]) for i, row in enumerate(ports) for k, j in row
    }
    assert all(graph[j, i] == v > 0 for (i, j), v in graph.items())
    # One common physical exterior. Pay the missing outward sums on a tree.
    path = list(pairwise(GUIDE))
    grid = nx.Graph(sorted(graph))
    grid.remove_edges_from(path)
    outside = {i: 0 for i in grid}
    outside.update(FIXED)
    outside.update(dict.fromkeys(GUIDE, 1))
    outside[GUIDE[0]] = outside[GUIDE[-1]] = -1
    moved = []
    for parent, child in reversed(list(nx.bfs_edges(grid, 0, sort_neighbors=sorted))):
        if outside[child]:
            moved.append([child, parent, outside[child]])
            outside[parent] += outside[child]
            outside[child] = 0
    assert not any(outside.values())
    prices = [graph[e] for e in path]
    return dict(
        release=source.RELEASE,
        manifest_sha256=info["manifest_sha256"],
        archive_sha256=info["archive_sha256"],
        seed=info["seed"],
        holders=list(GUIDE),
        priorities=prices,
        exterior_charges=[[i, q] for i, q in FIXED.items()],
        exterior=moved,
    )


def setup(n, chart, neutral=False):
    sites = GUIDE[:n]
    links = list(pairwise(sites))
    order = sorted(range(n - 1), key=lambda i: chart["priorities"][i])
    marker = 4 if neutral else 5
    tags = dict.fromkeys(sites, 0 if neutral else 1)
    tags[sites[0]] = marker
    s = Sector([links[i] for i in order], tags, [0 if neutral else -2] * (n - 1))
    at = np.array([sites.index(s.owners[w.index(marker)]) for w in s.words])
    assert len(s.layers) == 3
    if not neutral:
        assert np.array_equal(
            np.array(s.fluxes)[:, np.argsort(order)], 2 * signs(n)[at]
        )
    return s, at, np.array(order)


def signs(n):
    return 1 - 2 * (np.arange(n)[:, None] < np.arange(1, n))


def ruler(n, chart):
    s, at, _ = setup(n, chart, neutral=True)
    measured = []
    for j in range(1, n):
        a = np.sqrt(2 / n) * np.cos((at + 0.5) * j * pi / n)
        odd = [np.linalg.norm(a - a[p]) ** 2 / 4 for p in s.swaps]
        measured.append(float(sum(odd)))
    h = np.array(measured)
    angles = np.arccos(1 - h)
    q = np.sqrt(2 / n) * np.sin(np.outer(np.arange(1, n), angles))
    np.testing.assert_allclose(q.T @ q, np.eye(n - 1), atol=1.0e-13, rtol=0)
    return h, angles, q


def replies(n, chart):
    s, at, _ = setup(n, chart)
    tag = signs(n)[at, 0]
    v = [(1 + z * tag) / np.sqrt(2 * n) for z in (-1j, 1j)]
    p = [
        np.array([abs(s.evolve(3 * t, x)[np.argsort(at)]) ** 2 for x in v])
        for t in range(1, 4 * n + 2)
    ]
    return np.asarray(p)


def read_history(p, angles, q):
    # Infer every pair of sine and cosine coefficients. Last sweep excluded.
    y = (p[:, 0] - p[:, 1]) @ signs(p.shape[2])
    z = np.exp(1j * np.outer(np.arange(1, len(p) + 1), angles))
    a = np.hstack([z.real, z.imag])
    fit = np.linalg.pinv(a[:-1])
    assert np.linalg.matrix_rank(a[:-1]) == a.shape[1]
    spec = fit @ y[:-1]
    weights = np.r_[-0.5 * np.ones(len(angles)), 0.5 / np.tan(angles / 2)] @ fit
    total = weights @ y[:-1]
    return dict(
        first=float(-spec[len(angles), 0]),
        held=float(y[-1, 0]),
        predicted=float(a[-1] @ spec[:, 0]),
        residual=float(abs(y - a @ spec).max()),
        weights_l1=float(abs(weights).sum()),
        error=(
            2 * p.shape[2] * abs(weights).sum() * abs(q).sum(axis=0) / abs(q[0])
        ).tolist(),
        by_link=total.tolist(),
        modes=((q.T @ total) / q[0]).tolist(),
    )


def curvature(n, layers, h, g, chi):
    # Interpolated stationary phase derivative, separate from the two launch test.
    a = 0.5 / np.tan(g)
    b = 0.5 / g - a
    return 1 - 32 * chi / n * (layers * a / h**2 + 2 * b / h - b / layers)


def read(mounted=False):
    chart = wiring(mounted)
    g, chi, digest = calibration()
    runs = {}
    for n in (4, 8, 12):
        h, k, q = ruler(n, chart)
        omega = 2 * g - 2 * np.arcsin(np.sin(g) * np.cos(k))
        p = replies(n, chart)
        record = read_history(p, omega, q)
        predicted = -2 / (n * np.tan(g) * h**2)
        np.testing.assert_allclose(predicted, record["modes"], atol=2e-11, rtol=0)
        assert record["first"] > 0 and record["residual"] < 1e-12
        ctrl = read_history(p, omega + np.r_[0.02, np.zeros(n - 2)], q)
        estimate = extent_inverse.infer((p[:, 0] - p[:, 1]) @ signs(n))
        control = extent_inverse.rival(n, g, setup(n, chart)[2], signs(n))
        np.testing.assert_allclose(
            estimate["measured_angles"], omega, atol=1e-11, rtol=0
        )
        np.testing.assert_allclose(estimate["rates"], g, atol=1e-10, rtol=0)
        np.testing.assert_allclose(
            control["rates"], [g] * (n - 2) + [0.67], atol=1e-10, rtol=0
        )
        runs[str(n)] = dict(
            inverse=estimate,
            last_changed=control,
            neutral_sum=h.tolist(),
            lines=omega.tolist(),
            response=record,
            first_shift_error=ctrl["residual"],
            weak_ratio=curvature(n, 3, h, g, chi).tolist(),
            terminal_difference=np.round(p[:, 0] - p[:, 1], 13).tolist(),
        )
    return dict(
        chart=chart, origin_sha256=digest, exchange=g, electric=chi, guides=runs
    )


if __name__ == "__main__":
    cli(read, __file__)
