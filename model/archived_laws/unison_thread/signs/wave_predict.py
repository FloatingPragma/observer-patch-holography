"""Use the ordinary contacts and measured first offers. No loop readings here."""

import json
import numpy as np
from . import priority, read, select
from .wave_run import HOME, N, pin


def source():
    return {
        k: select.digest(HOME / k)
        for k in ("manifest.json", "contacts.json", "first.npz")
    }


def data():
    info = json.loads((HOME / "contacts.json").read_bytes())
    manifest = json.loads((HOME / "manifest.json").read_bytes())
    if any(manifest[k] != v for k, v in pin("ordinary").items()) or info["passes"] != N:
        raise ValueError("changed start")
    with np.load(HOME / "first.npz") as f:
        return info, dict(f)


def centered(y):
    a = y.reshape(len(y), -1).T
    return (a - a.mean(axis=1, keepdims=True)) / np.sqrt(3)


def model(info, tape, edges):
    opening = tape["lo"][0] - tape["hi"][0]
    direct = read.predict(info, tape["lab"], opening, N)
    fixed = read.predict(info, tape["lab"], opening, N, circulation=False)
    d = centered(direct - fixed)
    left, s, right = np.linalg.svd(d, full_matrices=False)
    u = left[:, :4]
    v = right[:4].T
    if s[3] <= 1e-6:
        raise ValueError("rank below four")
    for w in (u, v):
        np.testing.assert_allclose(w.T @ w, np.eye(4), rtol=0, atol=1e-10)
    np.testing.assert_allclose(v.sum(0), 0, rtol=0, atol=1e-10)
    opening[edges] *= -1
    inverted = read.predict(info, tape["lab"], opening, N)
    even, corners = select.compare(info, tape["lab"])
    if not np.all(even[0, edges]):
        raise ValueError("odd reversal")
    keep = np.ones(direct.shape[1], dtype=bool)
    keep[corners[edges]] = False
    return direct, fixed, inverted, keep, u, v, s


def select_edges(info, tape):
    even = select.compare(info, tape["lab"])[0][0]
    indices = np.flatnonzero(even)
    sizes = abs(tape["lo"][0] - tape["hi"][0])
    edges = []
    lengths = []
    for e in indices[np.argsort(-sizes[indices], kind="stable")[:100]]:
        group = [*edges, int(e)]
        result, _, _ = priority.carry(info, tape, tape["close"], group)
        lengths.append(result["through"])
        if result["through"] == N:
            edges = group
        if len(edges) == 16:
            break
    return edges, lengths


def report():
    info, tape = data()
    edges, lengths = select_edges(info, tape)
    direct, _, inverted, keep, _, _, s = model(info, tape, edges)
    return dict(
        inputs=source(),
        edges=edges,
        common=lengths,
        singular=s[:4].tolist(),
        outside=int(keep.sum()),
        separation=float(np.linalg.norm((direct - inverted)[:, keep]) / np.sqrt(3)),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
