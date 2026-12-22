"""Conservation of a two-field current in centered, uninterrupted repair records."""

import argparse
import json
from pathlib import Path

import numpy as np

from ...chime import conditioning, memory
from .. import covariance, observer, reader

OUTPUT = Path(__file__).with_suffix(".json")
H = 1 / 3


def flux(edges, area, A, B):
    """Sum (f_u-f_v)(A_u B_v-A_v B_u) on edges for each normalized test f."""
    u, v = edges.T
    overlap = (area[:, None] * A**2).T @ (B**2)
    if np.any(overlap <= 0):
        raise ValueError("zero spatial overlap")
    first = (A[u] ** 2 + A[v] ** 2).T @ (B[u] * B[v])
    second = (A[u] * A[v]).T @ (B[u] ** 2 + B[v] ** 2)
    return (first - second) / overlap


def currents(a, b, edge):
    """Input [block, time, mode]. Anchor each field at its own first opening."""
    a = a[:, :1] * a[:, 1:]
    b = b[:, :1] * b[:, 1:]
    x, y = a.mean(axis=2), b.mean(axis=2)
    clock = x[:, None, :-1] * y[None, :, 1:] - x[:, None, 1:] * y[None, :, :-1]
    space = np.einsum("bti,cti->bct", a[:, 1:-1] @ edge, b[:, 1:-1])
    return np.diff(clock, axis=-1), space / edge.size


def estimates(matrix):
    """All ordered distinct pairs, then every delete-one-block replicate."""
    n = len(matrix)
    if n < 3 or matrix.shape[1] != n:
        raise ValueError("need at least three blocks")
    m = matrix.copy()
    m[np.arange(n), np.arange(n)] = 0
    total = m.sum(axis=(0, 1))
    deleted = (total - m.sum(axis=0) - m.sum(axis=1)) / ((n - 1) * (n - 2))
    return np.vstack((total / (n * (n - 1)), deleted))


def summary(time, space):
    t, s = estimates(time), estimates(space)

    def measure(x):
        return dict(value=float(x[0]), se=float(np.std(x[1:]) * np.sqrt(len(x) - 2)))

    def report(x, y):
        return dict(
            time=measure(x),
            predicted=measure(H**2 * y),
            residual=measure(x - H**2 * y),
            reversed_residual=measure(x + H**2 * y),
        )

    x, y = t.mean(axis=1), s.mean(axis=1)
    return dict(
        by_lag=[
            dict(lag=i + 2, **report(u, v)) for i, (u, v) in enumerate(zip(t.T, s.T))
        ],
        equal_weight=report(x, y),
    )


def readings(address):
    log, tape, _, receipt = observer.receive(address)
    other = observer.receive(address, 1279)[-1]
    if receipt["active_sha256"] != other["active_sha256"]:
        raise ValueError("receiver mismatch")
    drive = reader.verify(log, tape)[0]
    data = reader.basis_inputs(log, tape, drive)
    start = np.arange(32, log["passes"] - 7, 8)
    if not len(start):
        raise ValueError("no complete block after the prefix")
    args = data["k"][1:], data["y"], data["p"][:, 1:], data["z"], data["d"], start, H
    x, p = covariance._prefix(*args, data["s"])[:2]
    r = covariance._residual(*args, x, p, 1)
    # At interior boundaries closing and opening both read the same position.
    y = r[..., ::3].copy()
    y[..., 1:] = (y[..., 1:] + r[..., 2:-1:3]) / 2
    plan = dict(receipt=receipt, peer=other, first=(start + 1).tolist(), count=len(start))
    return log, plan, y.transpose(0, 2, 1)


def bands(edges, k, modes):
    """Resolve the open upper boundary on the archived level-three graph."""
    low = (1 <= k) & (k < 4)
    # Eigensolvers can return the exact 4 just below the cutoff. Only
    # exclude a rounded-down mode after checking an integer eigenvector.
    for j in np.flatnonzero(np.abs(k - 4) < 1e-10):
        v = modes[:, j]
        scaled = 3 * v / np.max(np.abs(v))
        witness = np.rint(scaled).astype(np.int64)
        degree = np.bincount(edges.ravel(), minlength=len(v))
        adjacent = np.zeros_like(witness)
        u, w = edges.T
        np.add.at(adjacent, u, witness[w])
        np.add.at(adjacent, w, witness[u])
        # L = D - A and M = D/6, so Lv = 4Mv iff Dv = 3Av.
        if (np.max(np.abs(scaled - witness)) > 1e-9
                or not np.array_equal(degree * witness, 3 * adjacent)):
            raise ValueError("unresolved mode at the open band boundary")
        low[j] = False
    return low, k >= 7


def run():
    sets = [readings(key) for key in (3, "repeat", "prospective")]
    log = sets[0][0]
    if any(other["faces"] != log["faces"] for other, _, _ in sets):
        raise ValueError("different charts")
    edges, area = memory.chart(log)[:2]
    k, V, _ = conditioning.modes(log)
    F = V / np.sqrt(area[:, None])
    lo, hi = bands(edges, k, F)
    edge = flux(edges, area, F[:, lo], F[:, hi])
    error = np.max(abs(edge - (k[lo, None] - k[None, hi])))
    if error > 1e-10:
        raise ValueError("spatial divergence or mode orientation")
    y = np.concatenate([row[2] for row in sets])
    return dict(
        inputs=[row[1] for row in sets],
        modes=[int(lo.sum()), int(hi.sum())],
        blocks=len(y),
        edge_error=float(error),
        gain=H**2,
        **summary(*currents(y[:, :, lo], y[:, :, hi], edge)),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    data = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.write:
        OUTPUT.write_text(data)
    else:
        print(data, end="")
