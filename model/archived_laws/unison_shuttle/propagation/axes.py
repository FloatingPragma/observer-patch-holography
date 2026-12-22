"""Rank of two measured response contrasts on the local reference clock."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import chi2

from . import before, home

HERE = home.HERE
ALPHA = 0.01 / 32
PLANE = np.array([[1, 1], [-1, 1], [0, -2]]) / np.sqrt([2, 6])


def rank(measured, left, right):
    if min(np.linalg.eigvalsh(left)[0], np.linalg.eigvalsh(right)[0]) <= 0:
        return None
    A = np.linalg.solve(np.linalg.cholesky(left), measured)
    white = np.linalg.solve(np.linalg.cholesky(right), A.T).T
    powers = np.linalg.svd(white, compute_uv=False) ** 2
    return dict(
        contrast=measured.tolist(),
        left=left.tolist(),
        right=right.tolist(),
        powers=powers.tolist(),
        tails=[chi2.sf(powers.sum(), 4), chi2.sf(powers[1], 2)],
    )


def panel(weights, f, y, kick, impulse, axes=PLANE):
    # Forecast rows, outcome columns. Pull both instruments back to single
    # readings so that neither the four writes nor the endpoints are reused.
    w = weights @ axes
    d = np.zeros((len(y), 2))
    d[68:] += w
    d[64:-4] -= w
    c = -np.cumsum(d, axis=0)
    c[-1] = 0
    r = kick.T @ axes
    return dict(
        electric=rank((d.T @ y - c.T @ f) @ axes, 3 * (d.T @ d), np.eye(2)),
        magnetic=rank(c.T @ impulse @ axes, c.T @ c, (39 / 25) * (r.T @ r)),
    )


def score(owner):
    f, idle, kick, impulse = home.channels(owner)
    if len(f) < 69:
        return []
    w = home.weights(owner["close"], f)["raw"][: len(f) - 68]
    opening = (owner["lo"] + owner["hi"]) / 2
    valid = np.lib.stride_tricks.sliding_window_view(idle[64:-1], 4).all(1)
    return [
        dict(
            quiet=quiet,
            **panel(w * valid[:, None] if quiet else w, f, opening, kick, impulse),
        )
        for quiet in (False, True)
    ]


def run(first, second, third, fourth):
    out = dict(plan=home.records.booking.digest(HERE / "AXES_PLAN.md"), alpha=ALPHA)
    for k, root, case, pin in (
        ("long", first, home.larger.KEY, home.larger.HERE / "level3"),
        ("short", second, home.replicate.KEY, home.larger.HERE / "level3_repeat"),
        ("held", third, home.held.KEY, HERE / "held_l3"),
        ("before", fourth, before.KEY, HERE / "before_l3"),
    ):
        out[k + "_digest"], packet = home.extract(root, case, pin)
        out[k] = score(packet)
    return out


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
