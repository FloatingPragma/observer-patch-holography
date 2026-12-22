"""Adjoint check from the signed crossings at actual appointments on each write."""

import numpy as np

from ...chime import sphere
from ...unison_loom.connection import Mesh
from . import audit, meter_check


def _crossings(info, lab, rows):
    """Retrace all tagged hands, including swaps during a neutral tail."""
    pairs = Mesh(info).ends
    codes = sphere._codes(info).reshape(len(info["faces"]), -1, 3)
    current = np.empty((info["passes"] - 1, len(pairs)), float)
    calls = [[] for _ in lab]
    sites = [row["origin"] for row in rows]
    for t, visits in enumerate(lab):
        words = codes[:, t].astype(int)
        paths, _, gains = audit._paths(pairs, visits, words)
        if t < len(current):
            current[t] = gains
        for i, row in enumerate(rows):
            if t >= row["t"]:
                continue
            if words[sites[i], 0] // 27 != row["q"] + 1:
                raise ValueError("lost discrepancy")
            path, sites[i], live = paths[sites[i]]
            if live != (t + 1 < row["t"]) or (not live and sites[i] != row["j"]):
                raise ValueError("different release")
            for e, src, dst, _, swap in path:
                if swap:
                    calls[t].append((i, e, 1 if src < dst else -1))
    return current.cumsum(axis=0), calls


def check(info, tape, rows):
    """Return unscaled Gram matrix and predicted and measured contrasts at unit gain.

    Columns of U are orthonormal gradient directions on the oriented seams.
    Both the source flux and the meter are projected into these coordinates.
    A reverse sweep accumulates each hand's signed future crossings in the
    same basis. This forms the adjoint without using endpoint differences.
    """
    if "seed" in info or len(tape["lab"]) != info["passes"]:
        raise ValueError("expected an observer window")
    rows = list(rows)
    flux, calls = _crossings(info, tape["lab"], rows)
    _, u = meter_check._modes(tuple(map(tuple, info["faces"])))
    meters = (tape["lo"][1:] + tape["hi"][1:]) / 2
    if meters.shape != flux.shape:
        raise ValueError("missing next opening")
    values = np.stack([flux, meters]) @ u
    n = len(rows)
    future = np.zeros((n, u.shape[1]))
    gram = np.zeros((n, n))
    contrast = np.zeros((n, 2))
    for r in range(len(flux) - 1, -1, -1):
        # Zero-based r denotes the close. Only later crossings see that kick.
        for i, edge, sign in calls[r + 1]:
            future[i] += sign * u[edge]
        gram += future @ future.T
        contrast += future @ values[:, r].T

    # Independently apply the accumulated projected fields in forward order.
    accumulated = np.zeros((2, u.shape[1]))
    direct = np.zeros_like(contrast)
    for t, events in enumerate(calls):
        for i, edge, sign in events:
            direct[i] += sign * (accumulated @ u[edge])
        if t < len(flux):
            accumulated += values[:, t]
    np.testing.assert_allclose(contrast, direct, atol=1e-9, rtol=1e-11)
    return gram, contrast[:, 0], contrast[:, 1]
