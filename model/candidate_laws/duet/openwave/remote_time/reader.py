"""Recover intermediate clock totals using just the sender's return table."""

from functools import lru_cache
import json
from pathlib import Path

import numpy as np


@lru_cache(maxsize=1)
def contacts():
    # The union of visits in the earlier reports fixes these contacts.
    path = Path(__file__).resolve().parents[1] / "radar" / "forced.json"
    partners = np.asarray(json.loads(path.read_bytes())["neighbours"])
    links = np.zeros((20, 20), dtype=int)
    links[np.arange(20)[:, None], partners] = 1
    if not (np.array_equal(links, links.T) and (links.sum(axis=1) == 3).all()):
        raise ValueError("Invalid contact map")
    return links


SOURCE = 13


def senders(b=SOURCE):
    adj = contacts()
    return [i for i in range(len(adj)) if i != b and not adj[i, b]]


def arms(home):
    return np.flatnonzero(contacts()[home])


@lru_cache(maxsize=20)
def ground(a):
    keep = np.delete(np.arange(20), a)
    reduced = (3 * np.eye(20, dtype=int) - contacts())[np.ix_(keep, keep)]
    g = np.zeros((20, 20), dtype=int)
    g[np.ix_(keep, keep)] = np.rint(60 * np.linalg.inv(reduced)).astype(int)
    np.testing.assert_array_equal(reduced @ g[np.ix_(keep, keep)], 60 * np.eye(19))
    return g


def setup(a, b=SOURCE):
    if a not in senders(b):
        raise ValueError("Keep the sender outside the source contacts")
    g = ground(a) / 60
    e, f = arms(a), arms(b)
    return g[e], g[f], g[np.ix_(e, f)]


def decode(a, probabilities, ticks, d, q, b=SOURCE):
    """Rows are conditional on the outgoing name. No intermediate data."""
    p = np.asarray(probabilities)
    n = np.asarray(ticks)
    if (
        p.shape != (3, 3)
        or n.shape != (3,)
        or not (
            np.all(p >= 0)
            and np.all(p <= 1)
            and np.allclose(p.sum(axis=1), 1)
            and np.all(n >= 0)
            and 0 < q <= d < 1
        )
    ):
        raise ValueError("Invalid port, clock or calibration")
    bas, star, t = setup(a, b)
    delta = p - bas[:, arms(a)]
    currents = np.linalg.solve(t, delta.T).T
    scale = 165 / (2 * d * q)
    questions = (bas + currents @ star) * scale
    questions[:, b] = 0
    questions[:, b] = n / d - questions.sum(axis=1)
    return questions


def fit(a, probabilities, ticks, d, q, b=SOURCE):
    """A general three-terminal correction and source residence weights."""
    bas, star, t = setup(a, b)
    z = np.linalg.inv(t)
    m = z @ (probabilities - bas[:, arms(a)]) @ z.T
    h = decode(a, probabilities, ticks, d, q, b)
    weights = np.linalg.solve(h[:, arms(b)], h[:, b])
    return m, weights


def predict(a, model, d, q, b=SOURCE):
    m, weights = model
    bas, star, t = setup(a, b)
    h = (bas + t @ m @ star) * 165 / (2 * d * q)
    h[:, b] = h[:, arms(b)] @ weights
    return h[:, arms(a)] * (2 * d * q / 165), d * h.sum(axis=1), h
