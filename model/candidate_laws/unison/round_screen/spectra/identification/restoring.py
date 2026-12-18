"""Separate restoring, side and transfer gains on unforced Arc records."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, eye
from scipy.sparse.linalg import splu

from ...geometry import chart
from .archive import PULSE, QUIET, RUNS, reports

PRECISION = 1 / 3  # detector precision only
RISK = .05 / len(RUNS)


def matrix(surface):
    edges = surface.edges
    weights = np.sqrt(surface.weight[:, None] / surface.area[edges])
    weights[:, 1] *= -1
    return csr_matrix((weights.ravel(), edges.ravel(), np.arange(0, edges.size + 1, 2)),
                      shape=(len(edges), len(surface.area)))


def normalized(x, operator=None):
    """Bound each contrast norm. Optionally bound its side differences too."""
    size = np.linalg.norm(x, axis=0)
    if operator is not None:
        size = np.maximum(size, np.linalg.norm(operator @ x, axis=0))
    return np.divide(x, size, out=np.zeros_like(x), where=size > 0)


def moments(tape, flux, G, m):
    """Choose projections from the next opening, score the previous close."""
    estimate = splu((G.T @ G + m*m*eye(G.shape[1])).tocsc())
    pin, rate, closing, pulse = np.moveaxis(tape["rate"], -1, 0)
    if np.any(pulse) or len(rate) != len(flux):
        raise ValueError("unforced consecutive writes required")
    total = np.zeros((3, 4))
    for start in range(1, len(rate), 64):
        stop = min(start + 64, len(rate))
        now = slice(start, stop)
        past = slice(start-1, stop-1)
        slope = G.T @ ((tape["lo"][now] + tape["hi"][now]).T / 2)
        smooth = estimate.solve(slope + m*pin[now].T)
        transfer = -(G.T @ flux[now].T)
        weights = (normalized(slope), normalized(smooth, G), normalized(transfer))
        readings = (G.T @ tape["close"][past].T, closing[past].T,
                    transfer, (rate[past] - rate[now]).T)
        for i, vector in enumerate(weights):
            for j, reading in enumerate(readings):
                total[i, j] += np.sum(vector * reading)
    return total


def confidence(total, count, peak, m, risk=RISK):
    """Outer box for edge, pin and transfer gain. Return None if unresolved."""
    X = total[:, :3]
    if np.linalg.matrix_rank(X) < 3:
        return None
    inv = np.linalg.inv(X)
    point = inv @ total[:, 3]
    edge, pin, _ = point
    s = PRECISION
    scale = np.sqrt(4*count*np.log(6/risk))
    weights = np.array([max(1., np.sqrt(peak)), 1., max(1., np.sqrt(peak))])
    factors = scale * (np.abs(inv) @ weights)
    contraction = np.linalg.norm(factors[:2]) / np.sqrt(s)
    if contraction >= 1:
        return None
    sigma = np.sqrt((1 + edge*edge + pin*pin)/s + (1 + m*m)*s/2)
    radius = factors * sigma / (1 - contraction)
    return {name: dict(value=float(value), radius=float(error))
            for name, value, error in zip(("edge", "pin", "transfer"), point, radius, strict=True)}


def analyze(root, level, seed):
    faces, tape, flux, _, info = reports(root, level, seed)
    surface = chart(faces)
    G = matrix(surface)
    m = float(np.sqrt(1.5) / (2*surface.radius))
    peak = 2 * float(np.max(G.power(2).sum(axis=0)))
    total = moments(tape, flux, G, m)
    box = confidence(total, len(flux) - 1, peak, m)
    return dict(**info, gain=m, peak=peak, moments=total.tolist(), confidence=box)


def run(root):
    return dict(law="Unison Arc", release=PULSE, unforced=QUIET, risk=RISK,
                runs=[analyze(root, level, seed) for level, seed in RUNS])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.archive), indent=2, allow_nan=False)
                           + "\n", encoding="utf-8")
