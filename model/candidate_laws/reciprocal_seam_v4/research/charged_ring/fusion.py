"""Join one sharp track to a filled alternating register using a modular load detector."""

from math import sqrt
from operator import index

import numpy as np


def mixer(k):
    if not 2 <= index(k):
        raise ValueError("Join at least two tracks")
    return np.exp(2j*np.pi*np.outer(np.arange(k), np.arange(k))/k)/sqrt(k)


def branches(u):
    """Row d after shifting only the last track back by the reported difference d."""
    k = len(u)
    if not np.allclose(u.conj().T @ u, np.eye(k), atol=1e-12, rtol=0):
        raise ValueError("Require one common unitary")
    # Old tracks are already alternating. The one vacant port h labels each minor.
    old = np.array([np.linalg.det(np.delete(u[:, :-1], h, axis=0)) for h in range(k)])
    fresh = u[(np.arange(k)[:, None]+np.arange(k)) % k, -1]
    return fresh*old


def audit(k):
    rows = branches(mixer(k))
    probabilities = (abs(rows)**2).sum(axis=1)
    target = (-1.)**(np.arange(k)+k-1)/sqrt(k)
    residual = rows-(rows @ target)[:, None]*target
    return dict(tracks=k, outcomes=probabilities.tolist(),
                worst=float(np.max(np.linalg.norm(residual, axis=1)/np.sqrt(probabilities))),
                copied_hole_fidelity=float(np.sum(abs(rows)**2*target**2)))
