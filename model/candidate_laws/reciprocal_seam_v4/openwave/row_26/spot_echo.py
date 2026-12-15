"""Compare all terminal degrees of freedom of two independent nine-holder trials."""

from itertools import combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from . import spot_counts as c
from . import spot_metric as m

OUT = Path(__file__).with_suffix(".json")
DIALS = np.array([1 / 4, 1 / 3, 5 / 12])
DESIGN = np.array(list(map(c.basis, c.SETTINGS)))


def launches(points):
    raw = np.array([m.feature(m.CENTRE + c.STEP * x) for x in points]) @ m.settings()
    weights = np.sum(abs(raw) ** 2, axis=1)
    return weights, raw / np.sqrt(weights[:, None])


def terminal(tag, points):
    """Last cut 16. Sum symmetric and alternating GH terms, including cross terms."""
    _, launch = launches(points)
    out = np.zeros((2, len(DIALS), len(points), len(points)))
    p = 2 * DIALS - 1 / 3
    for g, h in combinations_with_replacement(range(1, 4), 2):
        sector = m.chart(g, h, tag, 0)
        a, positions = m.starts(sector, tag, g, h)
        inputs = [a]
        weights = [(1 - p) / 6]
        if g != h:
            b = m.starts(sector, tag, h, g)[0]
            inputs = [(a + b) / np.sqrt(2), (a - b) / np.sqrt(2)]
            weights.append(p / 3)
        starts = np.hstack(inputs)
        for stop in range(1, 16):
            starts = m.evolve_step(sector, sector.layers[stop % 5], starts)
        batches = [arm @ launch.T for arm in np.hsplit(starts, len(inputs))]
        for left, a in zip(batches, weights, strict=True):
            for right, b in zip(batches, weights, strict=True):
                pieces = np.array(
                    [
                        left[positions == i].conj().T @ right[positions == i]
                        for i in range(9)
                    ]
                )
                pair = np.stack(
                    (abs(pieces.sum(axis=0)) ** 2, (abs(pieces) ** 2).sum(axis=0))
                )
                out += (a * b)[None, :, None, None] * pair[:, None]
    return out


def recover(gains, signs):
    """Interpolate the squared overlap, normalized at the common central launch."""
    gram = signs / signs[0, 0] * np.outer(gains, gains)
    return np.linalg.solve(DESIGN, np.linalg.solve(DESIGN, gram).T)


def geometry(gains, ordered):
    """Pull back sqrt(2) times a unit projector. Use only the measured Gram data."""
    k = 2 * recover(gains, ordered)
    norm = np.linalg.solve(DESIGN, gains)
    # Jets in offset units at zero of the 14 functions, divided by launch gain.
    v = np.eye(14)[0]
    d = np.eye(14)[1:4]
    h = (
        np.eye(14)[np.array([[4, 7, 8], [7, 5, 9], [8, 9, 6]])]
        * (1 + np.eye(3))[:, :, None]
    )
    base = v / (v @ norm)
    tangent = (d - np.outer(d @ norm, base)) / (v @ norm)
    aux = (d @ norm)[:, None, None] * tangent[None]
    second = (h - (h @ norm)[:, :, None] * base - aux - aux.swapaxes(0, 1)) / (v @ norm)
    metric = tangent @ k @ tangent.T
    inv = np.linalg.inv(metric)
    jet = second.reshape(9, 14)
    normal = jet - jet @ k @ tangent.T @ inv @ tangent
    curvature = (normal @ k @ normal.T).reshape(3, 3, 3, 3)
    scalar = np.einsum("ij,kl,ijkl", inv, inv, curvature - curvature.swapaxes(1, 2))
    return {"metric": (metric / c.STEP**2).tolist(), "scalar": float(scalar)}


def pilot(launch):
    # Each pair has two positive-port probabilities for relative settings 0 and -π/2.
    a = launch.conj() @ launch.T
    return (1 + np.stack((a.real, a.imag))) / 2


def report():
    gains, init = launches(c.SETTINGS)
    data = []
    for tag in (4, 5):
        full, unread = terminal(tag, c.SETTINGS)
        rows = []
        for s, a, b in zip(DIALS, full, unread, strict=True):
            rows.append(
                dict(
                    s=s,
                    terminal=a[0, :3].tolist(),
                    pinched=b[0, :3].tolist(),
                    **geometry(gains, a),
                )
            )
        data.append(
            dict(
                tag=tag,
                records=rows,
                central_loss_slope=float(6 * (unread[2, 0, 0] - unread[0, 0, 0])),
            )
        )
    return dict(
        manifest_sha256=m.reg.DIGEST,
        cut=16,
        reference_ports=pilot(init)[:, 0, :3].tolist(),
        rows=data,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
