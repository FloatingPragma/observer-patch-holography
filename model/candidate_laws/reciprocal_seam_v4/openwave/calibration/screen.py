"""Two spatial frequencies on one polarizable length-two guide."""

from itertools import combinations
import json

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ... import source
from ...research.free_records.box import cli
from ..local_energy import branch


IDS = (2, 5, 21)
PORTS = (24, 7, 23)
PATTERNS = {"broad": (1, 1), "fine": (1, -1)}
Z = np.array([[-2, -2], [2, -2], [2, 2]])
START = np.ones(3) / np.sqrt(3)
N = 128


def ports(mounted):
    info = source.check_chart(mounted)
    runs = json.loads((source.RUNS / "manifest.json").read_text())
    row = next(q for q in runs["runs"] if q["level"] == 1 and q["seed"] == info["seed"])
    with np.load(source.RUNS / row["archive"]) as a:
        raw = a["primary_rows"]
        p, _ = source.native_inputs(a["neighbors"], a["reverse"], raw)
    ranks = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    links = {(i, j): int(ranks[i, s]) for i, t in enumerate(p) for s, j in t}
    graph = nx.Graph(list(links))
    for i, j in [(2, 5), (5, 21), *zip(IDS, PORTS)]:
        assert links[i, j] == links[j, i] > 0
    assert [links[2, 5], links[5, 21]] == [10, 11]
    assert nx.is_connected(graph.subgraph(set(graph) - set(IDS)))
    return info


def ops(u, g, chi):
    basis = np.eye(3)
    d = np.diag(((Z + u) ** 2).sum(axis=1) * chi)
    return [expm(-1j * (d + g * np.outer(v, v))) for v in np.diff(basis, axis=0)]


def modes(t):
    r, v = np.linalg.eig(t)
    order = np.argsort(-np.angle(r))
    assert np.linalg.norm(v.conj().T @ v - np.eye(3)) < 1e-12
    return r[order], v[:, order]


def trial(u, g, chi):
    a, b = ops(u, g, chi)
    t = b @ a
    r, v = modes(t)
    weights = v.conj().T @ START
    tail = (
        sum(
            4 * abs(weights[i] * weights[j]) / abs(r[i] - r[j])
            for i, j in combinations(range(3), 2)
        )
        / N
    )
    stationary = (v * abs(weights) ** 2) @ v.conj().T
    path = (v @ (weights[:, None] * r[:, None] ** np.arange(1, N + 1))).T
    mean = path.T @ path.conj() / N
    assert np.linalg.norm(mean - stationary, ord="nuc") < tail + 1e-12
    p = np.diag(mean).real
    ext = np.array([-1 - u[0], 1 + u[0] - u[1], -1 + u[1]])
    return (
        dict(exterior=ext.tolist(), lower=p.tolist(), field=(p @ Z + u).tolist()),
        mean,
        stationary,
        tail,
    )


def response(pattern, g, chi, basis):
    h = np.array(pattern)
    plus, a, x, bt = trial(h, g, chi)
    minus, b, y, ct = trial(-h, g, chi)
    gain = float((np.array(plus["field"]) - minus["field"]) @ h / 4)
    proj = np.diag(Z @ h)
    power = basis.conj().T @ proj @ basis
    delta = basis.conj().T @ (b - a) @ basis / 4
    terms = [
        float(2 * (power[i, j] * delta[j, i]).real)
        for i, j in combinations(range(3), 2)
    ]
    terms.append(float((power.diagonal() @ delta.diagonal()).real))
    assert abs(sum(terms) + gain - 1) < 1e-12
    return dict(
        pattern=list(pattern),
        plus=plus,
        minus=minus,
        gain=gain,
        limit=float(1 + np.trace(proj @ (x - y)).real / 4),
        bound=float(bt + ct),
        screening_01_02_12_diag=terms,
    )


def read(mounted=False):
    info = ports(mounted)
    cal = branch.read()
    a, b = ops(np.zeros(2), cal["g"], cal["chi"])
    r, v = modes(b @ a)
    assert abs(abs(v[:, 0] @ START) - 1) < 1e-13
    return dict(
        release=info["release"],
        manifest_sha256=info["manifest_sha256"],
        owners=list(IDS),
        exterior_ports=list(PORTS),
        priorities=[10, 11],
        sweeps=N,
        lines=(-np.angle(r[1:] / r[0])).tolist(),
        responses={
            k: response(p, cal["g"], cal["chi"], v) for k, p in PATTERNS.items()
        },
    )


if __name__ == "__main__":
    cli(read, __file__)
