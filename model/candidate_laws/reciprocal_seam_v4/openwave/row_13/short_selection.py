"""Choose signed releases from two sweeps of duration readings, then test them."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

from . import free_pair_gap as calibrated

OUT = Path(__file__).with_suffix(".json")
F = calibrated.t.f
UNIT = 10**9


def digits(x):
    return np.rint(np.asarray(x) * UNIT).astype(np.int64).tolist()


def select(g):
    """Two trial rays. No stationary line, price gap or endpoint test as input."""
    gates = [g.layer(row).tocsr() for row in F.LAYERS]
    costs = [g.generator(row).tocsr() for row in F.LAYERS]
    inverse = [gate.conj().T.tocsr() for gate in gates]

    def score(v):
        path = [v]
        for gate in gates * 2:
            path.append(gate @ path[-1])
        price = np.zeros_like(path[-1])
        for i in reversed(range(8)):
            j = i % 4
            price = inverse[j] @ price + costs[j] @ path[i]
        return price / 2

    n = len(g.y)
    cost = LinearOperator((n, n), matvec=score, dtype=np.complex128)
    values, columns = eigsh(cost, k=2, which="SA", tol=1e-9, v0=np.cos(np.arange(n)))
    order = np.argsort(values)
    x = columns[:, order]
    assert np.linalg.norm(x.conj().T @ x - np.eye(2)) < 1e-9
    for j, a in enumerate(values[order]):
        assert np.linalg.norm(score(x[:, j]) - a * x[:, j]) < 1e-8
    return x


def uniform(g, x):
    """Erase neutral labels in the index, symmetrize, then restore the labels."""
    w, stride, _, _ = g.data
    _, ix, size = np.unique(
        np.where(w == 0, 4, w) @ stride, return_inverse=True, return_counts=True
    )
    total = np.zeros((len(size), 5, x.shape[-1]), complex)
    np.add.at(total, ix, x.reshape(len(w), 5, -1))
    return (total[ix] / size[ix, None, None]).reshape(x.shape)


def prepare(g):
    raw = select(g)
    averaged = uniform(g, raw)
    x = np.column_stack([averaged[:, 0], raw[:, 1] - averaged[:, 1]])
    assert np.linalg.norm(x - raw) < 1e-7
    return x / np.linalg.norm(x, axis=0)


def panel(side, source):
    g, _ = F.panel(side)
    x = prepare(g)
    data, cols = calibrated.lines(side, source)
    assert all(np.array_equal(i, j) for i, j in zip(data, g.data, strict=True))
    y = cols.reshape(-1, 2)
    assert np.linalg.norm(uniform(g, y) - y) < 1e-11
    weights = abs(y.conj().T @ x) ** 2
    assert np.max(weights[:, 1]) < 1e-20
    edge, grouped, tail, triple = F.cuts.masks(data[0])
    even = np.eye(5)
    for k in (0, 2, 4):
        even = even @ (np.eye(5) + g.signs[k]) / 2
    visits, endpoints = [], []
    wave = np.column_stack([x, y])
    for i, row in enumerate(F.LAYERS * 2):
        e = g.y @ (abs(wave[:, :2]) ** 2)
        odd = []
        for k in row:
            z = wave[:, :2]
            odd.append((abs(z - g.gates[k][0] @ z) ** 2).sum(0) / 4)
        visits.append(dict(square=digits(108 * e), odd=digits(odd)))
        r = wave.reshape(-1, 5, 4)
        det = abs(g.det @ r) ** 2
        p = (abs(r) ** 2).sum(1)
        tag = (abs(even @ r) ** 2).sum(1)
        endpoints.append(
            dict(
                tags_no_cut=digits(tag[edge & grouped].sum(0)),
                tags_no_gap=digits(tag[grouped & ~tail].sum(0)),
                no_cut=digits((p - det)[edge].sum(0)),
                no_gap=digits(1 - p[tail].sum(0) - det[triple].sum(0)),
            )
        )
        wave = g.layer(row) @ wave
        if i == 3:
            z = np.diag(y.conj().T @ wave[:, 2:])
            assert np.linalg.norm(wave[:, 2:] - y * z) < 2e-11
            angles = source["phases" if side == "N" else "angles"]
            assert (
                max(abs(z - np.exp(-1j * np.array(angles[:2]) / source["unit"]))) < 1e-9
            )
    return dict(
        odd_copy=digits((1 - weights) / 2),
        visits=visits,
        endpoints=endpoints,
    )


def read():
    chart = calibrated.s.wiring()
    out = dict(**chart, unit=UNIT, companion=1557806145)
    for side, path in [("N", calibrated.N_PHASE), ("P", calibrated.P_PHASE)]:
        raw = path.read_bytes()
        source = json.loads(raw)
        assert all(source[k] == v for k, v in chart.items())
        out[side] = dict(
            calibration_sha256=sha256(raw).hexdigest(), **panel(side, source)
        )
    return out


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
