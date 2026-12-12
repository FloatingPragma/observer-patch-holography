"""A one-bin interference experiment and a terminal identity comparison."""

from . import measure as M
from ...row_13.fragment_threshold import joint
from scipy.linalg import eigh
from scipy.sparse import diags
import numpy as np


def compact_data(data):
    w, flux, connected, start, *_ = data
    # Occupied block in positions 0 through 7 with all three other links fixed.
    first = connected & (start == 0)
    order = np.flatnonzero(first & (flux[:, -1] == 0))
    q, p, _, _, weak, L, _, x = M.opened()
    rows = [tuple(5 if j in a else 1 for j in range(8)) for a in weak]
    idx = {tuple(w[i, :8]): i for i in order}
    order = np.array([idx[a] for a in rows])
    assert np.array_equal(flux[order, :7], p[::90])
    h = x / 2 + diags((p * p).sum(axis=1) / 18)
    E, V = eigh((L.T @ h @ L).toarray())
    assert E[0] < 2 < E[1]
    source = np.zeros((len(w), 5))
    source[order] = V[:, 0].reshape(-1, 5)
    C = np.eye(5)
    for a, b in joint.PAIRS:
        move = np.arange(6)
        move[a], move[b] = move[b], move[a]
        C = C @ (np.eye(5) - M.colour(tuple(move))[0]) / 2
    assert np.max(abs(C @ C - C)) < 1e-12
    assert abs(np.trace(C) - 1) < 1e-12
    valid = np.array([joint.association(y, 2) for y in w])
    return first, source.ravel(), C, valid


def run(data, lines):
    w, flux, connected, start, H, T, *_ = data
    first, source, C, valid = compact_data(data)
    a, e0, _ = lines[0]
    b, e1, _ = lines[1]
    # A localized filter and its ten translates. Every compact placement
    # has the same translated amplitude up to its translation character.
    loading = []
    tag = []
    for wave, e, _ in lines:
        v = wave.reshape(-1, 5)
        p = np.sum(abs(v) ** 2, axis=1)
        tag.append(
            dict(
                compact=float(p @ connected),
                nearest=10 * float(p @ (first & valid)),
                odd=10 * float(np.sum(abs(v[first] @ C) ** 2)),
                joint=10 * float(np.sum(abs(v[first & valid] @ C) ** 2)),
            )
        )
        loading.append(float(10 * abs(np.vdot(source, wave)) ** 2))
    cross = np.vdot(b, np.repeat(first, 5) * a)
    b = b * (cross / abs(cross))
    contrast = abs(cross)
    assert np.linalg.norm(T @ b - b * np.exp(-1j * M.PITCH)) < 1e-11
    panels = []
    shape = (len(w), 5)
    for time in [0, 250000, 500000, 1000000]:
        phase = (e1 - e0) * time
        packet = (a + b * np.exp(-1j * phase)) / np.sqrt(2)
        prob = np.sum(abs(packet.reshape(shape)) ** 2, axis=1)
        moves = np.bincount(start[connected], weights=prob[connected], minlength=10)
        expect = (tag[0]["compact"] + tag[1]["compact"]) / 20 + contrast * np.cos(
            M.X * M.PITCH - phase
        )
        assert np.max(abs(moves - expect)) < 1e-10
        panels.append(
            dict(
                time=time,
                compact=moves.tolist(),
                miss=1 - moves.sum(),
                peak=int(np.argmax(moves)),
            )
        )
    return dict(loading=loading, tags=tag, panels=panels)
