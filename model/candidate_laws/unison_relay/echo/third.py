"""Third loop means conditional on the delivered opening and first two currents."""

import numpy as np

from ...unison_loom.reader import adjoint


def _advance(links, force, current, p, theta):
    # The central current commutes with both blocks. Diagonalize iB so
    # exp(-p B) has eigenvalues exp(i p lambda), independently of theta.
    out = np.empty((len(p), *links.shape[-3:]), complex)
    for block, charge in ((slice(3), 2), (slice(3, 5), -3)):
        values, basis = np.linalg.eigh(1j * force[..., block, block])
        phase = p[:, None, None] * values
        phase += (charge * theta[:, None] * current)[:, :, None]
        rotated = links[..., block, block] @ basis
        out[..., block, block] = (rotated * np.exp(1j * phase)[..., None, :]) @ adjoint(
            basis
        )
    out[..., :3, 3:] = 0
    out[..., 3:, :3] = 0
    return out


def _rings(mesh, links, *, gradient):
    """Batched prefix and suffix products in the receiver's corner order."""
    if gradient:
        total = np.zeros_like(links)
    else:
        traces = np.empty((len(links), mesh.corners, 4))
    for corners, ids, reverse in mesh.rings:
        steps = links[:, ids]
        steps[:, reverse] = adjoint(steps[:, reverse])
        m = ids.shape[1]
        prefix = [np.eye(5)]
        for j in range(m):
            prefix.append(steps[:, :, j] @ prefix[-1])
        if not gradient:
            diag = prefix[-1].diagonal(axis1=-2, axis2=-1)
            a, b = diag[..., :3].sum(-1), diag[..., 3:].sum(-1)
            traces[:, corners] = np.stack((a.real, a.imag, b.real, b.imag), -1)
            continue
        suffix = np.eye(5)
        for j in reversed(range(m)):
            step = steps[:, :, j]
            rest = prefix[j] @ suffix
            term = np.where(reverse[:, j, None, None], -step @ rest, rest @ step)
            np.add.at(total, (slice(None), ids[:, j]), term * (6 / m))
            suffix = suffix @ step
    if not gradient:
        return traces
    anti = (total - adjoint(total)) / 2
    common = anti.trace(axis1=-2, axis2=-1) / 5
    return anti - common[..., None, None] * np.eye(5)


def predict(mesh, gain0, gain1, links0, force0, p, theta):
    """Pairwise p = kick * drift, theta = drift / 6, on one history.

    Use the reported partner order at each write for the two gains. Return
    the four real rate channels per corner and ||B0 + B1||_F per link.
    """
    p, theta = np.asarray(p, float), np.asarray(theta, float)
    if p.ndim != 1 or p.shape != theta.shape:
        raise ValueError("expected paired one-dimensional parameter arrays")
    traces = np.empty((len(p), mesh.corners, 4))
    norms = np.empty((len(p), len(mesh.pair)))
    for start in range(0, len(p), 256):
        rows = slice(start, start + 256)
        links1 = _advance(links0, force0, gain0, p[rows], theta[rows])
        force = force0 + _rings(mesh, links1, gradient=True)
        norms[rows] = np.linalg.norm(force, axis=(-2, -1))
        links2 = _advance(links1, force, gain0 + gain1, p[rows], theta[rows])
        traces[rows] = _rings(mesh, links2, gradient=False)
    return traces, norms
