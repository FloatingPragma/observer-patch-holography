"""Check exact records and a direct spectral control on the 61 sampled faces."""

import json
import numpy as np

from . import read as r


def test_receipt():
    assert r.run() == json.loads(r.OUT.read_bytes())


def test_finite_control():
    _, links, start, c, h, v, table = r.make()
    q = sum(w for w in table.values() if w > 0)
    receipt = json.loads(r.OUT.read_bytes())
    geometry = json.loads(r.OUT.with_name("rings.json").read_bytes())
    edges, _, full, A, _ = r.esc.topology(geometry)
    # This finite compression bounds neither sign by itself. It is a check
    # that does not use the polynomial construction.
    L = np.array(full, float) @ np.diag(
        1 / np.sqrt(np.array(A.diagonal(), float).ravel())
    )
    ix = [edges.index(z) for z in links] + list(range(len(edges), len(edges) + 11))
    V = np.zeros((sum(L.shape),) * 2)
    u = np.diag(
        [1.0] * len(links) + list(np.sqrt(np.array(h.diagonal(), float).ravel()))
    )
    V[np.ix_(ix, ix)] = u @ np.array(v / q, float) @ u
    a, d, b = np.linalg.svd(L, full_matrices=False)
    assert max(d) <= 3

    def price(t):
        angle = 2 * np.arcsin(t * d / 6)
        f = angle / np.sin(angle)
        G = np.eye(L.shape[0]) + (a * (f - 1)) @ a.T
        F = (b.T * f) @ b
        U = -t * G @ L / 6
        return t * np.trace(np.block([[G, U], [U.T, F]]) @ V) / 36

    eps = 1e-5
    for key, z in [
        ("additive", price(1)),
        ("common_gain_derivative", (price(1 + eps) - price(1 - eps)) / (2 * eps)),
    ]:
        lo, hi = receipt[key]
        assert lo < z < hi
    # Free flight twice on the expanded chart. Only electric data at the spoke.
    first = np.eye(sum(L.shape))
    second = first.copy()
    first[len(edges) :, : len(edges)] = -L.T / 3
    second[: len(edges), len(edges) :] = L / 3
    P = second @ first
    V = P @ V @ P.T
    assert np.max(abs(np.diag(V))) < 1e-14
    V = P @ V @ P.T
    e = edges.index((664, 667))
    assert abs(V[e, e] - float(r.R(receipt["second_step_664_667"]))) < 1e-14
