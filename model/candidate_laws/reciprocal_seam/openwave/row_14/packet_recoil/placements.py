"""Blindly transport the same ten stocks over every eligible path."""

import numpy as np

from ...row_13.uniform_release.measure import columns, template, require
from .meter import SLOTS, CENTRE


def census(g, tree, paths, modes, s):
    # Because every initial transposition is a tree path, the delivered
    # current is characterized by its divergence on that tree.
    paths = sorted(paths)
    n = len(paths)
    W = columns(g, tree, range(len(g))) @ modes
    opening = np.array(s.q, dtype=float) @ W
    edge = np.array([[s.index(a, b) for a, b in zip(p, p[1:])] for p in paths])
    arc = modes[edge[:, :, 0]] * edge[:, :, 1, None]
    cost = np.sum(arc**2, axis=-1)
    slot = np.rint(abs(9 * SLOTS - 9 * CENTRE[:, None])) <= 9
    first = []
    weights = []
    gross = []
    for sector in range(2):
        q = template()
        if not sector:
            q = np.where(q == 1, 1, -3 - q)
        source = q[:, :9]
        identity = source @ slot.T / 3
        K = np.exp(-cost[:, None, :] * source[None, :, :] ** 2 / 72)
        gain = K.mean(axis=(1, 2)) * 0.9
        G = np.einsum("xi,pik->pxk", source, W[np.asarray(paths)[:, :9]]) - opening
        a = np.empty((n, 81, 10))
        for h in range(9, -1, -1):
            a[:, :, h] = np.exp(-np.sum(G**2, axis=2) / 72)
            if h:
                G -= source[None, :, h - 1, None] * arc[:, None, h - 1, :]
        normal = (a**2).sum(axis=(1, 2))
        amplitude = K * a[:, :, :-1] * a[:, :, 1:]
        first.append(np.sum(a**2 * identity, axis=(1, 2)) / normal)
        weights.append(amplitude.sum(axis=(1, 2)) / normal)
        gross.append(gain)
    ratio = weights[1] / weights[0]
    ideal = gross[1] / gross[0]
    require(ideal.min() > 1, "Every nonzero illuminated chart")

    def stats(values):
        return {
            "positive": int((values > 1e-12).sum()),
            "negative": int((values < -1e-12).sum()),
            "unresolved": int((abs(values) <= 1e-12).sum()),
            "minimum": float(min(values)),
            "maximum": float(max(values)),
        }

    return {
        "paths": n,
        "actual_ratio_minus_one": stats(ratio - 1),
        "uniform_ratio_minus_one": stats(ideal - 1),
        "initial_neutral_through_one": stats(first[0]),
        "simultaneous": int(((ratio > 1 + 1e-12) & (first[0] > 1e-12)).sum()),
        "first_placement": [float(ratio[0]), float(first[0][0])],
        "first_lower_ratio": next((paths[k] for k, x in enumerate(ratio) if x < 1 - 1e-12), None),
        "first_negative_centre": next(
            (paths[k] for k, x in enumerate(first[0]) if x < -1e-12), None
        ),
    }
