"""Response of the mobile four-stock probe to the reflected pair."""

import argparse
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import splu

from .....receipts import matches
from ...band_drift.band import costs
from ...composite.field_release.motion import N, clean, preparation, transfer
from ...composite.measure import ETA, Z
from ...sphere import Survey, Vacuum

HERE = Path(__file__).resolve().parent
RIM = np.arange(5) * 256


def grounded(s):
    a, b = np.array(s.full.seams).T
    A = csr_matrix((np.ones(len(a), np.int64), (a, b)), shape=(len(s.g),) * 2)
    L = -A - A.T
    L.setdiag(3)
    return L, splu(L[1:, 1:].tocsc().astype(float))


def station(s):
    # C2 probes on the same chart, extra kth pole orientations under
    # cyclic relabelling. Only k=0 is the nominated source.
    data, probes, keys, signs = preparation(s)
    U = []
    for k in range(5):
        i, j = np.roll(RIM, -k)[2:4]
        U.append((int(i), int(j)))
        keys[k] = s.full.index[tuple(sorted((i, j)))]
        signs[k] = 4 if i < j else -4
    signs[5] = 0
    signs[6:] *= -1
    dist = nx.multi_source_dijkstra_path_length(nx.Graph(s.full.seams), list(RIM))
    for f in probes:
        assert min(dist[row["owner"]] for row in data["samples"][f]) >= 5
    return data, probes, keys, signs, U


def sources(s):
    sides = []
    for k in range(5):
        x = np.zeros((len(s.g), 2), np.int64)
        a, b, c, d = np.roll(RIM, -k)[1:]
        x[[a, b, c, d]] = 1
        x[b, 0] = x[c, 1] = -3
        sides.append(x)
    return sides


def phases(s, vac, keys, signs):
    # Computed independently from global c5 modes and from c2 records.
    P, X = transfer(vac, keys, signs)
    X = X[:, 6:, :5]
    H = (vac.c[keys] @ vac.modes) * signs[:, None] / 6
    u, v = H[:5], H[6:]
    _, omega = costs(vac)
    theta = np.arcsin(omega / 3)
    n = np.arange(N + 1)[:, None, None]
    T = n[:, 0] * theta
    F = np.exp((np.cos(T) - 1) @ (v * v).T)
    G = np.exp(-0.5 * np.sum(u * u, axis=1))
    assert np.ptp(G) < 1e-12
    # Receiver displacement and source-dependent static phase.
    _, solver = grounded(s)
    q = np.column_stack(sources(s))
    y = np.vstack((np.zeros(q.shape[1]), solver.solve(q[1:].astype(float))))
    i, j = np.array([s.full.seams[k] for k in keys[6:]]).T
    drop = (y[i] - y[j]) * signs[6:, None]
    mean = (drop[:, 1::2] + drop[:, ::2]) / 2
    delta = drop[:, 1::2] - drop[:, ::2]
    P = P[:, 6:, None] + n * mean / 54
    Y = ((1 - np.cos(T))[:, None, :] * v[None, :, :]) @ u.T
    W = (np.sin(T)[:, None, :] * v[None, :, :]) @ u.T
    assert np.max(abs(X - n * delta / 54 - 2 * W)) < 1e-11
    assert np.max(abs(delta + 36 * (v * omega) @ u.T)) < 1e-11
    # A separate protocol first writes R by a single full swap from L,
    # ages it by a fixed number of c2 steps, then adds the local probe.
    variants = {}
    for age in (0, 1, 8, 32):
        r = np.exp(-1j * age * theta) * u[0]
        A, contrast = response(r, u[0], v, T, F, P[:, :, 0], X[:, :, 0], W[:, :, 0])
        variants[str(age)] = (A.real, -contrast.imag)
    assert np.max(abs(variants["0"][1])) < 1e-16
    return F, G, P, X, Y, variants


def response(r, u, v, T, F, P, X, W, s=1):
    """One source, any real exit displacements v and any initial R field r."""
    A = np.exp(np.vdot(r, u) - 0.5 * (np.vdot(r, r) + u @ u))
    B = (1 - np.exp(1j * T)) @ ((r.conj() - u) * v).T
    contrast = (
        -np.exp(-1j * (P + W))
        * F
        * np.sin(X / 2)
        * (np.conj(s) * A * np.exp(B) - s * A.conjugate() * np.exp(-B.conj()))
    )
    return A, contrast


def signals(d, F, G, P, X, Y):
    # Imaginary and real parts of the first swap insertion are the
    # energy and opposite-current preparations.
    A = ETA / (12 * Z) * F[:, :, None] * G * np.sin(X / 2)
    gap = np.sum(d[:, None] * A * np.sin(P) * np.sinh(Y), axis=1)
    current = -np.sum(d[:, None] * A * np.cos(P) * np.cosh(Y), axis=1)
    assert np.max(abs(current[:, 0])) < 1e-14
    assert np.max(abs(gap[:, [1, 2]] - gap[:, [4, 3]])) < 1e-14
    assert np.max(abs(current[:, [1, 2]] + current[:, [4, 3]])) < 1e-14
    return dict(
        first_contact=[
            int(np.flatnonzero(np.any(x != 0, axis=1))[0])
            for x in X.transpose(2, 0, 1)[:3]
        ],
        high_minus_low=gap[:, :3].tolist(),
        opposite_current=current[:, 1:3].tolist(),
        angular_mean=np.mean(gap, axis=1).tolist(),
    )


def measure():
    s = Survey(4)
    data, probes, keys, signs, U = station(s)
    vac = Vacuum(s.full)
    F, G, P, X, Y, variants = phases(s, vac, keys, signs)
    rows = {}
    for i, (face, (d, _)) in enumerate(probes.items()):
        sl = slice(36 * i, 36 * i + 36)
        rows[face] = signals(d, F[:, sl], G, P[:, sl], X[:, sl], Y[:, sl])
        rows[face]["local_swap"] = {
            age: dict(
                source_gap=w,
                at_12_24_48=(ETA / (24 * Z) * signal[[12, 24, 48], sl] @ d).tolist(),
            )
            for age, (w, signal) in variants.items()
        }
    return clean(
        dict(
            **{k: v for k, v in data.items() if k != "samples"},
            source_bonds=U,
            source_gap=G[0],
            waits=N,
            probes=rows,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    result = measure()
    if parser.parse_args().verify:
        assert matches(HERE / "readings.json", json.loads(json.dumps(result)))
        print("Checked motion contrast.")
    else:
        print(json.dumps(result, indent=2))
