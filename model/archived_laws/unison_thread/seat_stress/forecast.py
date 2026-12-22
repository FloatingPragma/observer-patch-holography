"""Field predictions from an opening and the ordered paired load reports."""

import json
from math import log, sqrt

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import splu

from ..reader import arrangements, field, ports
from . import settle


def circuits(mesh):
    d = np.zeros((mesh.n, len(mesh.pair)))
    a, b = mesh.pair.T
    d[a, np.arange(len(a))] = 1
    d[b, np.arange(len(a))] = -1
    c = np.zeros((mesh.corners, len(a)))
    for corners, ids, backwards in mesh.rings:
        c[corners[:, None], ids] = np.where(backwards, -1, 1)
    if (d @ c.T).any() or not np.all(np.abs(c).sum(0) == 2):
        raise ValueError("orientation")
    return d, c


def project(d, g):
    """Same home changes. Zero loop sums. Fix one additive constant."""
    m = csr_matrix(d[1:])
    solve = splu((m @ m.T).tocsc())
    return (m.T @ solve.solve(m @ g.T)).T


def path(mesh, opening, currents):
    """Yield loop prediction BEFORE the corresponding gain can act."""
    link = field.pulses(ports.H[mesh.port], opening / sqrt(12))
    electric = np.zeros_like(link)
    for t in range(len(currents) + 1):
        traces, gradient = field.loops_and_gradient(mesh, link)
        yield traces, electric, gradient
        if t < len(currents):
            electric = (
                electric + currents[t, :, None, None] * field.Y - field.H * gradient
            )
            link = link @ field.drift(electric)


def predictions(head, lab, opening):
    mesh, left, right, a, _, x = arrangements(head, lab)
    gain = (x - a)[:-1]
    d, c = circuits(mesh)
    gradient = project(d, gain)
    np.testing.assert_allclose(gradient @ c.T, 0, atol=1e-10)
    np.testing.assert_allclose((gradient - gain) @ d.T, 0, atol=1e-10)
    omit = ((left == 2) & (right == 2))[:-1]
    omit[:1] = False
    currents = dict(
        full=gain, gradient=gradient, reversed=-gain, omit_last=np.where(omit, 0, gain)
    )
    predictions = {
        label: np.stack([t for t, _, _ in path(mesh, opening, g)])[1:]
        for label, g in currents.items()
    }
    return predictions, int(np.count_nonzero(gain)), int(np.count_nonzero(gain[omit]))


def compare(pred, observed):
    m = pred["full"]
    if m.shape != observed.shape or not np.isfinite(observed).all():
        raise ValueError("bad observations")
    if m.size == 0:
        return dict(count=0, compatible=None, rivals={})
    chi = float(np.sum((observed - m) ** 2) / 3)
    z = (chi - m.size) / sqrt(2 * m.size)
    rivals = {}
    for name, other in pred.items():
        if name == "full":
            continue
        expected = float(np.sum((m - other) ** 2) / 6)
        ratio = float(np.sum((observed - other) ** 2) / 6 - chi / 2)
        rivals[name] = dict(
            expected=expected,
            log_ratio=ratio,
            separated=abs(z) < 4 and ratio > log(900),
        )
    return dict(count=m.size, chi_square=chi, z=z, compatible=abs(z) < 4, rivals=rivals)


def report(replay=False):
    out = {}
    for key, head, lab, opening, rate in settle.read(replay):
        pred, count, omit = predictions(head, lab, opening)
        out[key] = dict(
            labels=len(lab), gains=count, last=omit, **compare(pred, rate[1:])
        )
    return out


if __name__ == "__main__":
    print(json.dumps(report(replay=True), indent=1, allow_nan=False))
