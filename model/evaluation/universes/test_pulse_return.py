"""Cross-check the asymptotic error with direct orthogonal diagonalization."""
from collections import Counter
from fractions import Fraction

import numpy as np

from .nine_doors import contacts
from .pulse_return import return_floor


def test_period_four_control():
    assert set(return_floor([[3, 4, 5]]*3 + [[0, 1, 2]]*3).values()) == {0}


def test_pulse_at_its_home():
    expected = [
        {Fraction(59, 800): 60},
        {Fraction(35666824579499, 927508213632000): 120,
         Fraction(6462522281, 160607482880): 60,
         Fraction(13683630934637, 309169404544000): 60},
    ]
    for level in (0, 1):
        near = contacts(level)
        out = return_floor(near)
        assert Counter(Fraction(v) for v in out.values()) == expected[level]
        n = len(near)
        m = np.zeros((n, n))
        m[np.arange(n)[:, None], near] = 1
        values, vectors = np.linalg.eigh(m)
        # One projector per distinct eigenvalue, including degeneracies.
        d = np.zeros_like(m)
        groups = np.split(np.arange(n), np.where(np.diff(values) > 1e-8)[0]+1)
        assert len(groups) == (6, 18)[level]
        for g in groups:
            c = values[g].mean()/3
            if abs(c) < 1e-8 or 1-abs(c) < 1e-8:
                continue
            p = vectors[:, g] @ vectors[:, g].T
            w = np.diag(p)[:, None]
            d += (w*w + (c*w-p)**2/(1-c*c))/2
        for key, error in out.items():
            assert abs(float(error)-d[key]) < 1e-11
