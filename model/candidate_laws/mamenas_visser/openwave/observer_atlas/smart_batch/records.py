"""Reproducible samples and simultaneous counting bounds."""

from hashlib import sha256
from math import log, sqrt

import numpy as np

FAMILY = 65536
ALPHA = 0.01


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def counts(rng, probabilities, shots):
    p = np.asarray(probabilities, dtype=float)
    if p.min() < -2e-12 or abs(p.sum() - 1) > 2e-12:
        raise ValueError("Incomplete detector law")
    flat = np.rint(np.maximum(0, p.ravel()) * 10**14).astype(np.int64)
    flat[flat.argmax()] += 10**14 - int(flat.sum())
    return rng.multinomial(shots, flat / 10**14).reshape(p.shape)


def radius(n, width=1, alpha=ALPHA):
    return width * sqrt(log(2 * FAMILY / alpha) / (2 * n)) + 2e-12
