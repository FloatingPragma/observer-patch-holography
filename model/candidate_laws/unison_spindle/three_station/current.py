"""Spacetime current from all signed contacts, timed using a supplied flight convention."""

import json
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import solve_triangular
from scipy.stats import chi2
from scipy.spatial import cKDTree

from . import routes

HERE = routes.HERE
RADII = (1 / 8, 1 / 16, 1 / 32, 1 / 64)


def gauss(pair, n, close, source):
    """Held charge-change readings. Whiten every independent closed flux."""
    D = np.zeros((n, len(pair)))
    a, b = pair.T
    D[a, np.arange(len(a))] = 1
    D[b, np.arange(len(b))] = -1
    lower = np.linalg.cholesky(3 * (D[:-1] @ D[:-1].T))

    def whiten(x):
        return solve_triangular(lower, x[:, :-1].T, lower=True).T

    y = whiten(close @ D.T)
    x = whiten(source)
    lag = np.roll(x, 1, axis=0)
    lag[0] = 0
    q = float(((y - x) ** 2).sum())

    def delta(z):
        return float((((y - z) ** 2).sum() - q) / 2)

    # Remove an arbitrary static offset independently at every home.
    w = source - source.mean(0)
    weights = w[:, a] - w[:, b]
    norm = np.abs(w).sum()
    reading = (weights * close).sum() / norm
    sigma = np.sqrt(3) * np.linalg.norm(weights) / norm
    dynamic = dict(
        measured=reading,
        prediction=(source * w).sum() / norm,
        sigma=sigma,
        lower=reading - 5 * sigma,
        weight=norm,
    )
    return dict(
        dynamic=dynamic,
        dof=y.size,
        residual=q,
        tail=chi2.sf(q, y.size),
        vs_none=delta(0.0),
        vs_delayed=delta(lag),
        gain=float((x * y).sum() / (x * x).sum()),
        error=float(1 / np.linalg.norm(x)),
    )


def traverse(info, tape, signs):
    m = routes.rec.reader.layout(info)
    table = routes.rec.words(info, m)
    T = info["passes"]
    # Read the entire word, not only the occupancy of a selected traveller.
    u, v, x, y = table.transpose(2, 0, 1)
    q = np.array(info["initial_loads"]) - 1
    q0 = q.copy()
    closes = np.zeros((T, len(q)), int)
    lengths = (
        routes.sky.round_chart(info["faces"]).xyz[np.asarray(info["faces"])].sum(1)
    )
    points = lengths / np.linalg.norm(lengths, axis=1, keepdims=True)
    a, b = m.pair.T
    chord = np.linalg.norm(points[a] - points[b], axis=1)
    window = 1 / len(m.visits)
    rho = np.array(RADII)
    peak = chord.max() * rho / window
    if max(peak) >= 1:
        raise ValueError("non-timelike step")
    # All travel at constant speed in an allocated subinterval. Pair losses
    # are accumulated on the two hands that actually exchanged.
    proper = np.sqrt(window**2 - (chord[:, None] * rho) ** 2)
    budget = np.zeros(len(rho))

    moving = 0
    moves = meet = 0
    for t in range(T):
        lag = np.zeros((m.n, len(rho)))
        for edges in m.visits:
            i, j = m.pair[edges].T
            if (q[i] + 1 != u[t, edges]).any() or (q[j] + 1 != v[t, edges]).any():
                raise ValueError("wrong incoming path")
            opposite = q[i] * q[j] == -1
            moved = u[t, edges] != x[t, edges]
            swap = moved & ~opposite
            if (opposite & ~moved).any() or np.any((q[i] * q[j])[swap] != 0):
                raise ValueError("unclassified moving branch")
            left, right = i[swap], j[swap]
            loss = window - proper[edges[swap]]
            lag[left], lag[right] = lag[right] + loss, lag[left] + loss
            moves += int(swap.sum())
            meet += int(opposite.sum())
            q[left], q[right] = q[right], q[left]
            q[i[opposite]] = q[j[opposite]] = 0
            if (q[i] + 1 != x[t, edges]).any() or (q[j] + 1 != y[t, edges]).any():
                raise ValueError("unaccounted creation or loss")
        closes[t] = q
        if np.any((lag[:, 0] > 0) & (signs[t] == 0)):
            raise ValueError("unmeasured moved hand")
        moving += int(np.count_nonzero(lag[:, 0]))
        budget += (lag**2).sum(0)
    assert np.array_equal(q + 1, info["final_loads"])
    assert abs(q).sum() + 2 * meet == abs(q0).sum()
    assert signs.shape == (T, m.n)
    return dict(
        min_chord=float(cKDTree(points).query(points, k=2)[0][:, 1].min()),
        writes=T,
        contacts=int(T * len(m.pair)),
        layers=len(m.visits),
        initial=int(abs(q0).sum()),
        moves=moves,
        annihilations=meet,
        survivors=int(abs(q).sum()),
        moving_signs=moving,
        active_signs=int(np.count_nonzero(signs)),
        peak=peak.tolist(),
        total_variation=(0.70 * np.sqrt(budget)).tolist(),
        transfer=gauss(m.pair, m.n, tape["close"], closes - q0),
        next_opening=gauss(
            m.pair, m.n, (tape["lo"][1:] + tape["hi"][1:]) / 2, closes[:-1] - q0
        ),
    )


def run(root):
    result = {}
    for k in routes.larger.KEYS:
        info, tape, signs, receipt = routes.larger.read(root, "spindle", k)
        row = traverse(info, tape, signs)
        result[k] = dict(receipts=receipt, **row)
        print(k, row, flush=True)
    return dict(radii=RADII, cases=result)


if __name__ == "__main__":
    (HERE / "current.json").write_text(
        json.dumps(run(Path(sys.argv[1])), indent=1, allow_nan=False) + "\n"
    )
