"""Recovered electric line contrasts on the two-lower guide."""

import json
from pathlib import Path

import networkx as nx
import numpy as np

from . import charged_edge as edge

OUT = Path(__file__).with_suffix(".json")
# Each triple gives two comparison frequencies and a held first line.
TRIANGLES = (
    ((28, 33, 0), (29, 33, 0), (28, 29, 1)),
    ((37, 43, 0), (38, 43, 1), (37, 38, 0)),
)


def estimate(panel):
    base = edge.decode(panel["returns"])[0]
    raw, double = edge.decode(panel["driven"])[0]
    if abs(base) <= 1e-6:
        raise ValueError("unresolved return")
    return -1j * ((raw - double) / np.sin(0.5) + 2 * double / np.sin(1)) / base


def selection(w, u, profiles):
    gap = (w[None, :] - w[:, None]) % (2 * np.pi)
    order = np.argsort(gap.ravel())
    delta = np.diff(gap.ravel()[order])
    separation = np.zeros_like(gap)
    separation.ravel()[order] = np.minimum(np.r_[delta, 0], np.r_[0, delta])
    power = abs(u.conj().T @ (profiles[:, :, None] * u)) ** 2
    allowed = (gap < np.pi) & (separation > 0.000115)
    return gap, power, allowed


def rank_test(ij, signals, n):
    # Each row tests a population contrast perpendicular to its observed direction.
    i, j = np.array(ij).T
    d = np.eye(n)[i] - np.eye(n)[j]
    x, y = np.asarray(signals).T
    matrix = np.column_stack((-y[:, None] * d, x[:, None] * d))
    return np.linalg.svd(matrix, compute_uv=False)


def recoverable(ij, signals, n):
    # Fix an edge and repeatedly add one point by intersecting two lines.
    points = np.zeros((n, n), complex)
    for (i, j), (x, y) in zip(ij, signals, strict=True):
        points[i, j], points[j, i] = x + 1j * y, -x - 1j * y
    assert abs(points[28, 33]) > 0.5
    known = [28, 33]
    for _ in range(n):
        size = len(known)
        for i in range(n):
            v = points[i, known]
            if i not in known and np.max(abs(np.outer(v, v.conj()).imag)) > 1:
                known.append(i)
        if len(known) == size:
            break
    return len(known)


def read():
    _, f, _, profiles, _ = edge.apparatus()
    w, u = edge.spectrum(f)
    gap, power, allowed = selection(w, u, profiles)

    def probe(i, j, port, gain=1.0):
        return edge.filtered(f, w, u, profiles[port], gap[i, j], gain)

    triangles = []
    for triangle in TRIANGLES:
        records = []
        for i, j, port in triangle:
            assert allowed[i, j]
            panel = probe(i, j, port)
            records.append(
                dict(
                    indices=[i, j],
                    port=edge.PROFILES[port][0],
                    omega=float(gap[i, j]),
                    signal=estimate(panel).real.tolist(),
                    raw=panel,
                )
            )
        a, b, c = np.array([v["signal"] for v in records])
        changed = estimate(probe(*triangle[-1], gain=1.25)).real
        triangles.append(
            dict(
                lines=records,
                predicted=(a - b).tolist(),
                changed=changed.tolist(),
                residual=float(np.linalg.norm(a - b - c)),
                changed_residual=float(np.linalg.norm(a - b - changed)),
            )
        )

    odd = allowed & (power[0] > 7e-5)
    graph = nx.from_numpy_array(odd, create_using=nx.DiGraph)
    assert nx.is_strongly_connected(graph)
    # The first two lines are held out. Neither passes the stronger power cut.
    pairs, responses = [], []
    for i, j in np.argwhere(allowed & (power.max(0) > 0.005)):
        port = int(np.argmax(power[:, i, j]))
        v = estimate(probe(i, j, port))
        assert np.linalg.norm(v.imag) < 1e-8
        if np.linalg.norm(v.real) > 0.5:
            pairs.append((i, j))
            responses.append(v.real)
    sv = rank_test(pairs, responses, len(w))
    return dict(
        manifest_sha256=edge.p.c.waves.step.PIN,
        holders=edge.p.PATH,
        triangles=triangles,
        odd_edges=int(odd.sum()),
        diameter=nx.diameter(graph),
        min_odd_power=float(power[0][odd].min()),
        calibration_lines=len(pairs),
        intersected_levels=recoverable(pairs, responses, len(w)),
        smallest_resolved_singular=float(sv[-4]),
        largest_null_singular=float(sv[-3]),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
