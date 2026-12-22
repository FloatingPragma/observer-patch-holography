"""Local comparisons of canonical corner memories. No graph spectrum in the sampler."""

from __future__ import annotations

import numpy as np

H = 1 / 3


def chart(log):
    """Each signed comparison has two owners. Number edges in increasing corner order."""
    t = np.array(log["faces"])
    a, b = t.ravel(), np.roll(t, -1, axis=1).ravel()
    edges, inverse, count = np.unique(
        np.sort(np.stack((a, b), axis=1), axis=1),
        axis=0,
        return_inverse=True,
        return_counts=True,
    )
    assert np.all(count == 2)
    directions = np.sign(b - a)
    slots = inverse.reshape(t.shape)
    weights = np.bincount(t.ravel()) / 6
    assert np.all((weights == 1) | (weights == 5 / 6))
    return edges, weights, slots, directions.reshape(t.shape)


def differences(x, edges, area):
    u = x / np.sqrt(area)
    return u[..., edges[:, 0]] - u[..., edges[:, 1]]


def divergence(y, edges, area):
    # Each end receives just its own signed displacement.
    return (
        np.bincount(edges[:, 0], weights=y, minlength=len(area))
        - np.bincount(edges[:, 1], weights=y, minlength=len(area))
    ) / np.sqrt(area)


def impulse(log):
    """The three last receipts of a home kick each of its corners equally."""
    faces = np.array(log["faces"])
    return np.bincount(faces.ravel(), weights=np.repeat(log["last_pass_gain"], 3)) / 3


def settings(level):
    return H / (2**level), (4 + level) * 4**level


def monitor(log, seed, *, mute_release=False, receipts=None):
    """Raw homodyne reports. Independent meters for imprecision and recoil.

    This is an exact sampler for the Gaussian circuit's output statistics.
    The integration variables x,p are private and never returned to the reader.
    """
    rng = np.random.default_rng(seed)
    edges, area, _, _ = chart(log)
    s, m = settings(log["level"])
    x, p = rng.normal(size=(2, len(area))) / np.sqrt(2)
    p += impulse(log)
    y = np.empty((m, 2, len(edges)))
    v = np.empty((m, len(area)))
    for r in range(m):
        for half in range(2):
            a = differences(x, edges, area)
            y[r, half] = a + rng.normal(size=len(a)) / np.sqrt(s)
            p += divergence(
                -H / 2 * a + rng.normal(size=len(a)) * np.sqrt(s / 4), edges, area
            )
            if half == 0:
                v[r] = p + rng.normal(size=len(p)) / np.sqrt(2 * s)
                x += H * p + rng.normal(size=len(p)) * np.sqrt(s / 2)
        if receipts is not None:
            receipts.close()
    if receipts is not None:
        receipts.first()
    # Weak early probe, an independent random signed momentum kick and final read.
    first = x + rng.normal(size=len(x)) / np.sqrt(2)
    j = rng.choice([-1.0, 1.0], len(p))
    p += j + rng.normal(size=len(p)) / np.sqrt(2)
    lag = 2 ** log["level"]
    for _ in range(lag):
        if receipts is not None:
            receipts.close()
        if mute_release:
            continue
        p -= H / 2 * divergence(differences(x, edges, area), edges, area)
        x += H * p
        p -= H / 2 * divergence(differences(x, edges, area), edges, area)
    return dict(edge=y, rate=v, early=first, kick=j, late=x, lag=np.array(lag))


def reports_at_gates(log, tape):
    edges, area, slots, sign = chart(log)
    s, _ = settings(log["level"])
    out = (tape["edge"][-1, -1] * np.sqrt(s))[slots] * sign
    assert np.all(np.bincount(slots.ravel(), weights=out.ravel()) == 0)
    return out
