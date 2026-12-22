"""Three independent SWAP-sign banks and their actual posted native rotations."""

import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.stats import binom
from model.candidate_laws.mamenas_visser import candidate as law

HERE = Path(__file__).resolve().parent
OPENWAVE = HERE.parents[1]
IDENTITY = np.eye(3)
SIZES = (1, 8, 64)


def triplet_turn(edge, s):
    generators = port_generators()
    a, b = edge
    terms = law.seam_terms(generators[a % 12], generators[b % 12])
    return law.seam_unitary(terms, s)[:3, :3].real


@lru_cache
def port_generators():
    return law.generators(*law.port_vectors())


def posting(m, minus):
    """Distribution of h=clip(2C−A−B,0,m) and s=√(2h/m)."""
    pmfs = [binom.pmf(np.arange(m + 1), m, p) for p in minus]
    like = np.convolve(pmfs[0], pmfs[1])
    cross = np.zeros(2 * m + 1)
    cross[::2] = pmfs[2]
    distribution = np.convolve(cross, like[::-1])
    indices = np.clip(np.arange(4 * m + 1) - 2 * m, 0, m)
    weights = np.bincount(indices, weights=distribution, minlength=m + 1)
    assert abs(weights.sum() - 1) < 2e-13
    return np.sqrt(2 * np.arange(m + 1) / m), weights


def public_setting(counts, n):
    aa, bb, ab = counts
    return math.sqrt(float(np.clip(2 * (2 * ab - aa - bb) / n, 0, 2)))


def clean(x):
    if isinstance(x, (float, np.floating)):
        return round(float(x), 13) or 0.0
    if isinstance(x, (complex, np.complexfloating)):
        return [clean(x.real), clean(x.imag)]
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, np.ndarray)):
        return [clean(v) for v in x]
    if isinstance(x, np.integer):
        return int(x)
    return x


def encode(result):
    return json.dumps(clean(result), indent=2, allow_nan=False) + "\n"
