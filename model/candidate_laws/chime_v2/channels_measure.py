"""Fresh local comparison circuits. Store reductions of public answers only."""

import json
from pathlib import Path
import numpy as np

from ..chime import conditioning, memory, ticks

HERE = Path(__file__).parent
DATA = HERE / "channels_data"


def weight(log):
    """Project the first corner of home 0 on the complete lowest positive triplet."""
    k, modes, B = conditioning.modes(log)
    cluster = modes[:, k < k[0] * (1 + 1e-8)]
    if cluster.shape[1] != 3:
        raise ArithmeticError("unexpected multiplicity")
    w = cluster @ cluster[log["faces"][0][0]]
    return w / np.linalg.norm(w), float(k[0]), B


def _batch(log, B, w, rng, count, lags):
    """The terminal measurements on different lags use different copies."""
    h = memory.H
    s, m = memory.settings(log["level"])
    n, edges = B.shape[1], B.shape[0]
    trials = count * len(lags)

    def noise(size=n):
        return rng.standard_normal((trials, size))

    x, p = noise() * np.sqrt(1.5), noise() * np.sqrt(1.5) + memory.impulse(log)
    reads = []
    # The estimator at the other end receives the projected report, never x,p.
    for _ in range(m):
        for half in range(2):
            diff = x @ B.T
            y = diff + noise(edges) / np.sqrt(s)
            reads.append(y @ (B @ w))
            p += (-h / 2 * diff + np.sqrt(s / 4) * noise(edges)) @ B
            if not half:
                reads.append((p + noise() / np.sqrt(2 * s)) @ w)
                x += h * p + np.sqrt(s / 2) * noise()
    early = (x + noise() / np.sqrt(2)) @ w
    impulses = rng.choice([-1.0, 1.0], size=p.shape)
    p += impulses + noise() / np.sqrt(2)
    late = []
    for step in range(1, max(lags) + 1):
        p -= h / 2 * ((x @ B.T) @ B)
        x += h * p
        p -= h / 2 * ((x @ B.T) @ B)
        if step in lags:
            idx = lags.index(step)
            late.append(x[idx * count : (idx + 1) * count] @ w)
    projected = np.stack(reads, axis=1).reshape(len(lags), count, -1)
    return projected, np.stack(
        [early, impulses @ w, np.concatenate(late)], axis=1
    ).reshape(len(lags), count, 3)


def acquire(level):
    log = json.loads((HERE / "records" / str(level) / "home.json").read_text())
    w, k, B = weight(log)
    seed = 616181 + level
    rng = np.random.default_rng(seed)
    # Restrict to the same m-round release budget. Mark every local count.
    lags = [1, 2, 3] if level == 0 else [1, 2, 4]
    _, m = memory.settings(level)
    stamps = ticks.Receipts(log)
    for _ in range(m):
        stamps.close()
    stamps.first()
    for _ in range(max(lags)):
        stamps.close()
    blocks = [
        _batch(log, B, w, rng, 256, lags) for _ in range(128 if level == 0 else 32)
    ]
    y = np.concatenate([b[0] for b in blocks], axis=1)
    z = np.concatenate([b[1] for b in blocks], axis=1)
    # Linear sufficient statistics of the actual preparation messages, one pair
    # per trial. Use the full projected sequence for one batch per lag as audit.
    from .channels import release_mean

    estimates = release_mean(log, y, w, k)
    DATA.mkdir(exist_ok=True)
    np.savez_compressed(
        DATA / f"level_{level}.npz",
        seed=seed,
        level=level,
        opening=log["records_sha256"],
        weights=w,
        k=k,
        lags=lags,
        terminal=z,
        forecast=estimates,
        preparation_sample=y[:, :256],
        **stamps.packet(),
    )


if __name__ == "__main__":
    for level in (0, 1):
        acquire(level)
