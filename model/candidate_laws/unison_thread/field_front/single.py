"""Shift tests in one history, independent of the paired closing-meter template."""

import json

import numpy as np
from scipy.linalg import eigh_tridiagonal

from ..field_return import audit, packet, read
from . import read as front


def compare(op, indices, gain, opening, loop, model, copies):
    # SVD projects out directions where changing the loop label has no effect.
    if indices[0] < 3 or indices[-1] >= front.T - 1 or np.any(np.diff(indices) != 1):
        raise ValueError("requires consecutive fresh reads with both neighbours")
    u, s, _ = np.linalg.svd(op, full_matrices=False)
    t = len(indices)
    values, v = eigh_tridiagonal(np.full(t, 2.0), np.full(t - 1, -1.0))
    sigma = np.sqrt(copies * (3 * values[:, None] + 39 / 25 * s**2))

    def white(x):
        return (v.T @ x @ u) / sigma

    y = opening[indices + 1] - opening[indices] - gain[indices]
    residual = white(y - loop[indices] @ op.T)
    out = {}
    for k, tag in ((-1, "earlier"), (1, "later")):
        d = white((model[indices] - model[indices + k]) @ op.T)
        sep = float(np.linalg.norm(d))
        if sep < 1e-10:
            raise ValueError("insufficient separation")
        diff = white(y - loop[indices + k] @ op.T)
        same = float(np.sum(residual * d) / sep)
        shifted = float(np.sum(diff * d) / sep)
        upper = (
            min(1.0, (3.0 - same) / (shifted - same))
            if shifted > same and same < 3
            else None
        )
        out[tag] = dict(
            partial_shift_below_three=upper,
            separation=sep,
            shift_residual=shifted,
            same_residual=same,
        )
    return out


def actual(key):
    info, tape, signs = packet.receive(key)
    gain = audit.validate(key, info, tape, signs)[0].astype(int)
    mesh = read.reader.layout(info)
    op, _ = front.geometry(info, mesh)
    # Reconstruct the means from the actual gain words and first opening, before
    # accessing the two scored channels on writes 3–78.
    x = tape["lo"][0] - tape["hi"][0]
    u = read.reader.pulses(read.ports.H[mesh.port], x / np.sqrt(12))
    e = np.zeros_like(u)
    model = []
    for row in gain:
        estimate, grad = read.reader.loops_and_gradient(mesh, u)
        model.append(front.measured_i(estimate))
        e += row[:, None, None] * read.reader.Y - read.reader.H * grad
        u = u @ read.reader.drift(e)
    opening = (tape["lo"] + tape["hi"]) / 2
    return (
        op,
        mesh.pair,
        (gain, opening, front.measured_i(tape["rate"]), np.stack(model)),
    )


def report():
    op, edges, one = actual("A")
    _, _, alt = actual("AX")
    diff = tuple(x - y for x, y in zip(one, alt, strict=True))
    out = dict(
        plan=front.run.digest(front.HERE / "SINGLE_PLAN.md"),
        packet=front.run.digest(packet.ROOT / "hashes.json"),
    )
    for name, data, copies, lo, hi, home, at in (
        ("out", one, 1, 4, 13, 53, 4),
        ("back", one, 1, 15, 77, 131, 16),
        ("paired_back", diff, 2, 15, 77, 131, 16),
    ):
        out[name] = {}
        for tag, keep in (
            ("local", np.any(edges == home, axis=1)),
            ("all", np.ones(len(edges), bool)),
        ):
            g, y, z, p = data
            params = g[:, keep], y[:, keep], z, p, copies
            out[name][tag] = dict(
                window=compare(op[keep], np.arange(lo - 1, hi), *params),
                onset=compare(op[keep], np.array([at - 1]), *params),
            )
    return out


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
