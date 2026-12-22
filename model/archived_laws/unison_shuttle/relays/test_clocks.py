"""Replay all clock bounds with the local extracts. No optimizer or fitting code."""

from collections import defaultdict, deque
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).parent
TRIPS = HERE.parent / "journeys"
SEEDS = ("717002", "818010", "919006", "1020040", "1130007")
BOOK = json.loads((HERE / "clocks.json").read_bytes())


def flood(graph, start):
    dist = [-1] * len(graph)
    dist[start] = 0
    queue = deque([start])
    while queue:
        i = queue.popleft()
        for j in graph[i]:
            if dist[j] < 0:
                dist[j] = dist[i] + 1
                queue.append(j)
    assert min(dist) == 0
    return dist


def normalize(x, gram):
    lengths = np.sqrt(((x @ gram) * x).sum(axis=1))
    return x / lengths[:, None]


def lengths(geometry, pairs):
    # Work in parent barycentric coefficients, without picking a 3D frame.
    centers, gram = geometry
    a, b = np.asarray(pairs).T
    dot = ((centers @ gram)[a] * centers[b]).sum(axis=1)
    assert (abs(dot) < 1).all()
    return dict(chord=np.sqrt(2 - 2 * dot), arc=np.arccos(dot))


@pytest.fixture(scope="module")
def geometry():
    assert BOOK["plan"] == sha256((HERE / "CLOCK_PLAN.md").read_bytes()).hexdigest()
    assert BOOK["receipts"] == sha256((HERE / "receipts.json").read_bytes()).hexdigest()
    assert set(BOOK["histories"]) == set(SEEDS)
    faces = np.load(HERE / "faces.npy", allow_pickle=False)
    assert BOOK["faces"] == sha256(faces.astype("<i4").tobytes()).hexdigest()
    assert faces.shape == (1280, 3)
    edge_list = sorted(
        {pair for tri in faces.tolist() for pair in combinations(sorted(tri), 2)}
    )
    assert len(edge_list) == 1920
    neighbors = [set() for _ in range(642)]
    incident = [set() for _ in neighbors]
    for e, (u, v) in enumerate(edge_list):
        neighbors[u].add(v)
        neighbors[v].add(u)
        incident[u].add(e)
        incident[v].add(e)
    roots = [v for v, adj in enumerate(neighbors) if len(adj) == 5]
    assert len(roots) == 12
    hops = np.array([flood(neighbors, v) for v in roots])
    assert set(hops[:, roots].ravel()) == {0, 8, 16, 24}
    c = 1 / np.sqrt(np.longdouble(5))
    gram = np.array([1, c, -c, -1])[hops[:, roots] // 8]
    bary = np.maximum(8 - hops.T, 0)
    assert (bary.sum(axis=1) == 8).all()
    corners = normalize(bary, gram)
    homes = normalize(corners[faces].sum(axis=1), gram)
    meters = normalize(corners[edge_list].sum(axis=1), gram)

    # Direct BFS on the line graph, with no use of corner-pair distances.
    line = [(incident[u] | incident[v]) - {e} for e, (u, v) in enumerate(edge_list)]
    direct = [(i, j) for i, v in enumerate(line) for j in v if i < j]
    for name, values in lengths((meters, gram), direct).items():
        assert BOOK["maximum"][name] == pytest.approx(float(max(values)), abs=1e-13)
    steps = np.array([flood(line, e) for e in range(len(line))], dtype=np.int16)
    return dict(meters=(meters, gram), homes=(homes, gram)), steps


def records(seed):
    pin = json.loads((HERE / "receipts.json").read_bytes())["histories"][seed]
    survey = json.loads((TRIPS / "survey.json").read_bytes())["histories"][seed]
    assert pin["manifest"] == survey["manifest"] and pin["writes"] == survey["closes"]
    with np.load(HERE / f"{seed}.npz", allow_pickle=False) as archive:
        a = dict(archive)
    cols = "t src e delta s d f Y Ynext close".split()
    assert sha256(b"".join(a[k].tobytes() for k in cols)).hexdigest() == pin["digest"]
    assert np.all(abs(a["delta"]) == 1) and np.all(abs(a["s"]) == 1)
    assert np.isfinite(a["close"]).all() and np.isfinite(a["Y"]).all()
    assert (
        len(a["t"]) == pin["targets"]
        and 2 <= min(a["t"]) <= max(a["t"]) <= pin["writes"]
    )
    self_edge = a["src"] == a["e"]
    assert np.all(a["delta"][self_edge] == 1)
    source = {
        (int(t), int(i)): int(s)
        for t, i, s in zip(
            a["t"][self_edge], a["src"][self_edge], a["s"][self_edge], strict=True
        )
    }
    assert len(source) == pin["sources"] == sum(self_edge.tolist())
    rows = defaultdict(list)
    for t, i, j, s in zip(
        *(a[k].tolist() for k in ("t", "src", "e", "s")), strict=True
    ):
        assert source[t, i] == s
        if i != j:
            rows[i, j].append(t)
    yield "meters", rows

    with np.load(TRIPS / f"{seed}.npz", allow_pickle=False) as archive:
        p, q = archive["parent"], archive["charge"]
    assert p.shape == q.shape == (pin["writes"], 1280)
    assert sha256(p.tobytes()).hexdigest() == survey["parent"]
    assert sha256(q.tobytes()).hexdigest() == survey["charge"]
    t, j = np.nonzero(p >= 0)
    i = p[t, j]
    assert (
        (t > 0).all() and (q[t, j] != 0).all() and np.array_equal(q[t, j], q[t - 1, i])
    )
    rows = defaultdict(list)
    for a, b, k in zip(i.tolist(), j.tolist(), t.tolist(), strict=True):
        if a != b:
            rows[a, b].append(k + 1)
    assert sum(map(len, rows.values())) == survey["moves"]
    yield "homes", rows


def verify(cert, n, rows, pairs, name, lengths):
    unit = 1 if name == "steps" else 1_000_000
    assert cert["unit"] == unit
    scaled = lengths * unit
    if unit != 1:
        # Ensure the independently evaluated floors are clear of a rounding tie.
        assert np.min(abs(scaled - np.rint(scaled))) > 1e-8
    costs = [int(x) for x in scaled]
    assert cert["aligned_floor"] == max(costs) / unit

    # The proof uses the first recorded label of each directed pair. These
    # labels need not be chronological in the cycle of stationary inequalities.
    indices = cert["cycle"]
    k = len(indices)
    p = cert["potential"]
    total = cert["total"]
    assert len(p) == n and all(type(x) is int for x in [*indices, total, *p])
    assert 2 <= k <= n and min(indices) >= 0 and max(indices) < len(pairs)
    walk = [pairs[e] for e in indices]
    assert len({i for i, _ in walk}) == k
    assert [j for _, j in walk] == [i for i, _ in walk[1:] + walk[:1]]
    assert cert["proof"] == [
        [i, j, min(rows[i, j]), costs[e]]
        for (i, j), e in zip(walk, indices, strict=True)
    ]
    assert total == sum(costs[e] for e in indices) > 0
    lower = Fraction(total, k * unit)
    pad = int(unit != 1)
    upper = Fraction(total + k * pad, k * unit)
    assert cert["lower"] == float(lower)
    assert cert["upper"] == pytest.approx(float(upper), abs=1e-15)
    assert float(lower) > BOOK["maximum"].get(name, 1)
    # Each pair has the same stationary inequality on every recorded label.
    # At upper speed take offsets p/(total+k*pad). Check in Python integers.
    for (i, j), w in zip(pairs, costs, strict=True):
        assert k * w <= total + p[j] - p[i]
        assert 0 < k * (w + pad) <= total + k * pad + p[j] - p[i]
    assert all(
        k * costs[e] == total + p[j] - p[i]
        for e, (i, j) in zip(indices, walk, strict=True)
    )


@pytest.mark.parametrize("seed", SEEDS)
def test_stationary_clocks(seed, geometry):
    locations, steps = geometry
    for kind, rows in records(seed):
        summary = BOOK["histories"][seed][kind]
        pairs = sorted(rows)
        assert summary["links"] == len(pairs)
        distances = lengths(locations[kind], pairs)
        if kind == "meters":
            distances["steps"] = steps[tuple(np.asarray(pairs).T)].astype(np.int64)
        assert set(summary) == {"links", *distances}
        for name, d in distances.items():
            verify(summary[name], len(locations[kind][0]), rows, pairs, name, d)
