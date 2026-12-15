"""Fixed directions in the signed colour survey. Rigorous bounds on whole spans."""

import json
from pathlib import Path
from functools import lru_cache

import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import spsolve

from ... import source
from ...cell import port_service

OUT = Path(__file__).with_suffix(".json")
S = 10**15
MANIFESTS = [
    "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3",
    "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594",
    "3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135",
    "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6",
]
PORTS = (0, 1, 2, 3, 8, 10)
# Orthogonal projections on n0−n2 and n8−n9 in their respective units.
SIGNS = np.array(
    [
        [1, 1, -1, -1, 0, 0],
        [0, 0, 0, 0, 1, 1],
        [1, -1, 1, -1, 0, 0],
        [0, 0, 0, 0, -1, 1],
    ],
    dtype=np.int64,
).T


def pilot():
    p = np.array(port_service())[:, :3, :3]
    g = np.einsum("iab,jba->ij", p, p - p.conj()).real
    d = np.eye(12)[[0, 8]] - np.eye(12)[[2, 9]]
    c = 1 / np.sqrt(5)
    units = np.sqrt([(1 + c) / 2, (1 - c) / 2])
    np.testing.assert_allclose(d @ g @ d.T, np.diag(4 * units**2), atol=1e-13, rtol=0)
    np.testing.assert_allclose(
        g[list(PORTS)] @ d.T / (2 * units), SIGNS[:, :2] * units, atol=1e-13, rtol=0
    )
    dy = np.eye(12)[0] - np.eye(12)[1]
    np.testing.assert_allclose(d @ g @ dy, 0, atol=1e-13, rtol=0)
    np.testing.assert_allclose(
        g[list(PORTS)] @ dy / (2 * units[1]),
        SIGNS[:, 2:] @ units[::-1],
        atol=1e-13,
        rtol=0,
    )
    return g, units


def chart(level):
    index = source.RUNS / "manifest.json"
    assert (
        source.digest(index)
        == "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
    )
    release = json.loads(index.read_bytes())
    assert release["release"] == "20261203-electric-seams-v1"
    arm = next(
        e for e in release["runs"] if e["level"] == level and e["seed"] == 2026120113
    )
    archive = source.RUNS / arm["archive"]
    assert source.digest(archive) == arm["archive_sha256"]
    with np.load(archive, allow_pickle=False) as f:
        assert f["level"] == level and f["seed"] == 2026120113
        peer, back, ports, raw, words = (
            f[k]
            for k in (
                "neighbors",
                "reverse",
                "mouths",
                "primary_rows",
                "first_receipts",
            )
        )
    slots, _ = source.native_inputs(peer, back, raw)
    names = np.flatnonzero(words[0] != 65535)
    assert names[0] == 0
    chart = {int(i): j for j, i in enumerate(names)}
    links = {(int(i), j): k for i in names for k, j in slots[i]}
    edges = []
    pairs = []
    for (i, j), k in links.items():
        assert (
            j in chart
            and back[i, k] == links[j, i]
            and words[i, j] >> 4 == 1
            and words[i, j] & 3 == k
        )
        if i < j:
            edges.append([chart[i], chart[j]])
            pairs.append([int(ports[i, k]), int(ports[j, links[j, i]])])
    g = nx.Graph()
    g.add_edges_from(edges)
    assert set(g) == set(range(len(names))) and nx.is_connected(g)
    hops = nx.eccentricity(g, 0)
    assert hops == int((words[0, names] >> 4).max())
    idx = np.arange(len(edges))
    b = csr_matrix(
        (np.tile([-1, 1], len(edges)), (np.repeat(idx, 2), np.ravel(edges))),
        shape=(len(edges), len(names)),
        dtype=np.int64,
    )
    assert set(np.ravel(pairs)) == set(PORTS)
    return arm, names, hops, b, np.array(pairs)


@lru_cache(maxsize=4)
def recover(level):
    arm, names, hops, b, pairs = chart(level)
    u, v = np.searchsorted(PORTS, pairs).T
    raw = SIGNS[u] - SIGNS[v]
    rhs = b.T @ raw
    lap = (b.T @ b).tocsc()
    x = spsolve(lap[1:, 1:], rhs[1:])
    # Certify the rounded solutions directly. One unit here means half a
    # port projection, since both ends of every comparison contribute.
    assert np.max(abs(x)) < 500 and b.shape[1] < 10000
    grid = np.vstack([np.zeros(4, np.int64), np.rint(x * S).astype(np.int64)])
    residual = (lap @ grid - S * rhs)[1:]
    assert np.max(abs(residual)) < 10000
    # Correct the rounded grid using its exact residual to avoid cancellation.
    correction = spsolve(lap[1:, 1:], residual)
    assert np.max(abs(correction)) < 10**10
    grid[1:] -= np.rint(correction).astype(np.int64)
    residual = (lap @ grid - S * rhs)[1:]
    assert np.max(abs(residual)) <= 4
    error = hops * abs(residual).sum(0)
    # The span on all holders is attained already on sources and sinks.
    val = grid[rhs[:, 1] != 0, 1]
    assert (
        max(val.min() - grid[:, 1].min(), grid[:, 1].max() - val.max()) <= 2 * error[1]
    )
    assert np.ptp(val) + 2 * error[1] >= np.ptp(grid[:, 1])
    return arm, names, hops, b, pairs, raw, grid, error


def report(level):
    arm, names, hops, b, pairs, raw, grid, error = recover(level)
    low, high = grid[:, :2].argmin(0), grid[:, :2].argmax(0)
    spans = np.ptp(grid, axis=0)
    # Strict rational brackets for the units a and b via a²,b²=(1±1/√5)/2.
    lower = [85065080, 52573111]
    upper = [x + 1 for x in lower]
    for j, (lo, hi) in enumerate(zip(lower, upper, strict=True)):
        assert (-1) ** j * (2 * lo**2 - 10**16) > 0
        assert (-1) ** j * (5 * (2 * hi**2 - 10**16) ** 2 - 10**32) > 0
        assert (-1) ** j * (5 * (2 * lo**2 - 10**16) ** 2 - 10**32) < 0
    span_bounds = []
    for lo, hi, t, e in zip(lower, upper, spans[:2], error[:2], strict=True):
        span_bounds.append(
            [lo * int(t - 2 * e) // (200 * S), 1 + hi * int(t + 2 * e) // (200 * S)]
        )
    a = span_bounds[0][0]
    z = span_bounds[1][1]
    return dict(
        level=level,
        seed=arm["seed"],
        manifest_sha256=MANIFESTS[level - 1],
        archive_sha256=arm["archive_sha256"],
        holders=len(names),
        contacts=len(pairs),
        max_hops=hops,
        mixed=int(np.count_nonzero(raw[:, 1])),
        unbalanced=int(np.count_nonzero(b.T @ raw[:, 1])),
        witnesses=np.stack([names[low], names[high]], axis=1).tolist(),
        residual_bound_over_grid=error.tolist(),
        span_millionths=span_bounds,
        aspect_upper_ppm=1 + z * 10**6 // a,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps([report(i) for i in range(1, 5)], indent=2) + "\n")
