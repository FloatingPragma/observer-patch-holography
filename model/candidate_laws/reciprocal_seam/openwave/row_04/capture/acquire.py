"""Simulate sharp locations and both blank contrasts on two receiving contacts."""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp

from ....electric import repair_terms
from ..charge_release import acquire as origin

HERE = Path(__file__).resolve().parent
UNIT = 10**12
AXES = np.array([np.eye(2), [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], np.diag([1, -1])])
BASIS = np.stack([np.kron(x, y) for x, y in product(AXES, repeat=2)])
INPUTS = np.array([[1, 1], [1, -1], [1, 1j], [1, -1j], [1, 0], [0, 1]], complex)
INPUTS /= np.linalg.norm(INPUTS, axis=1)[:, None]
WORDS = np.array(list(product([0, 1], repeat=3)))
CONTACTS = [19, 40, 95]
DELAYS = [0, 15, 43, 150]
HOLDS = [*range(1, 9), 13, 43, 150]


def fixture(archive):
    f, _, _, meta = origin.source(origin.native.MANIFEST if archive else None)
    assert meta["pairs"][1]["seam"] == CONTACTS[0]
    pairs = [f.edges[j] for j in CONTACTS]
    assert pairs == [(10, 11), (26, 60), (65, 67)]
    assert (
        sorted(
            (t.left, t.right, t.flux, int(2 * t.amplitude)) for t in repair_terms(6, 0)
        )
        == [(4, 5, 3, 1)] * 2 + [(5, 4, 0, -1)] * 2
    )
    graph = nx.Graph(f.edges)
    dist = nx.multi_source_dijkstra_path_length(graph, pairs[0], weight=None)
    assert [min(dist[a], dist[b]) for a, b in pairs] == [0, 9, 8]
    occupied = {x for p in pairs for x in p}
    assert len(occupied) == 6
    extra = sorted(set(graph) - occupied)[:9]
    loads = np.ones(80, int)
    rho = sp.zeros(80, 1)
    for x in extra:
        rho[x] = 1
    for u, v in pairs:
        loads[u], loads[v] = 2, 0
        rho[u] = -3
    assert [
        j for j, (u, v) in enumerate(f.edges) if abs(loads[u] - loads[v]) == 2
    ] == CONTACTS
    D = sp.zeros(80, len(f.edges))
    for i, (u, v) in enumerate(f.edges):
        D[u, i] = 1
        D[v, i] = -1
    b = D[1:, :]
    grad = b.T * (b * b.T).inv() * b
    e = b.T * (b * b.T).inv() * rho[1:, :]
    assert D * e == rho
    c = sp.Matrix(f.c.astype(int))
    assert c.T * grad == sp.zeros(27, len(f.edges))
    assert np.array_equal(abs(f.c[40]), abs(f.c[95]))
    anchors = np.array(grad[CONTACTS, CONTACTS], float)
    G = np.array([float(e[i]) for i in CONTACTS])
    desc = {
        k: meta[k]
        for k in (
            "release",
            "manifest_sha256",
            "run_index_sha256",
            "archive_sha256",
            "seed",
            "ldc_sha256",
        )
    }
    desc.update(
        contacts=[list(map(int, p)) for p in pairs],
        distances=[0, 9, 8],
        extra=extra,
        gradients=[str(e[i]) for i in CONTACTS],
        design_sha256=sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
    )
    return f, G, anchors, desc


def histories(f, g, H, delay, n, m):
    """Remove the link shifts in the measured address basis at each boundary."""
    assert n >= m >= 1
    z = np.zeros((8, len(f.k)), complex)
    phases = np.ones(8, complex)
    for k, mask in (
        (1, [1, 0, 0]),
        (delay, [0, 0, 0]),
        (n - m, [0, 1, 0]),
        (m, [0, 1, 1]),
    ):
        x = WORDS * mask * 3
        a = x @ f.write[:, CONTACTS].T
        rot = f.phase**k
        d = (rot - 1) * a
        phi = -k * ((x @ H * x).sum(axis=1) + 2 * x @ g) / 108 + abs(a) ** 2 @ rot.imag
        z *= rot
        phases *= np.exp(1j * (phi + (z.conj() * d).sum(axis=1).imag))
        z += d
    b = z @ z.conj().T
    t = np.diag(b).real
    return phases[:, None] * phases.conj() * np.exp(b - (t[:, None] + t[None, :]) / 2)


def observe(R):
    out = []
    for x in INPUTS:
        # Amplitude 1/sqrt(2) for the source blank and 1/2 for two openings.
        y = np.repeat(x, 4)
        rho = (R * y[:, None] * y.conj() / 8).reshape(2, 4, 2, 4).sum(axis=(0, 2))
        assert np.linalg.eigvalsh(rho)[0] > -1e-12
        obs = np.einsum("mij,ji->m", BASIS, rho)
        assert np.max(abs(obs.imag)) < 1e-12 and 0 <= obs[0].real <= 1
        p = (1 - obs[0].real) / 2
        out.append(np.rint(UNIT * np.r_[obs.real, p, p]).astype(np.int64).tolist())
    return out


def settings():
    return sorted(
        {(t, 4, 2) for t in range(51)}
        | {(t, n + lag, n) for t, n, lag in product(DELAYS, HOLDS, [0, 1])}
    )


def run(archive):
    f, g, H, meta = fixture(archive)
    records = {}
    for t, n, m in settings():
        key = f"{t}/{n}/{m}"
        R = histories(f, g, H, t, n, m)
        records[key] = observe(R)
    R = histories(f, g, H, 43, 4, 2)
    marked = R * (WORDS[:, 0, None] == WORDS[:, 0])
    shuffled = np.kron(R[::4, ::4], (R[:4, :4] + R[4:, 4:]) / 2)
    return dict(
        **meta,
        unit=UNIT,
        inputs=["X+", "X-", "Y+", "Y-", "Z+", "Z-"],
        columns=[a + b for a, b in product("IXYZ", repeat=2)]
        + ["failed_stay", "failed_move"],
        records=records,
        marked=observe(marked),
        shuffled=observe(shuffled),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", action="store_true")
    parser.add_argument("--write", action="store_true")
    p = parser.parse_args()
    res = run(p.archive)
    path = HERE / "reports.json"
    if p.write:
        path.write_text(json.dumps(res, indent=2) + "\n")
    else:
        assert res == json.loads(path.read_bytes())
