"""Replay each modular detector outcome without assuming an antisymmetric output."""

from itertools import permutations
from math import factorial, sqrt

import numpy as np
import pytest

from ..filled_arms.independent import parallel
from .fusion import audit, branches, mixer


def alternating(k):
    v = np.zeros((k,)*k, complex)
    for w in permutations(range(k)):
        v[w] = (-1)**sum(x > y for i, x in enumerate(w) for y in w[i+1:])/sqrt(factorial(k))
    return v


@pytest.mark.parametrize("k", range(2, 7))
def test_every_placement(k):
    target = alternating(k)
    before = np.zeros_like(target)
    before[(slice(0, k-1),)*(k-1)+(k-1,)] = alternating(k-1)
    out = parallel(mixer(k), before)
    pointer = (np.indices(out.shape).sum(axis=0)-sum(range(k))) % k
    for d in range(k):
        branch = np.where(pointer == d, out, 0)
        assert np.linalg.norm(branch)**2 == pytest.approx(1/k)
        if d:
            assert abs(np.vdot(target, branch)) < 1e-14
        fixed = np.roll(branch, -d, axis=-1)
        assert np.linalg.norm(fixed-np.vdot(target, fixed)*target) < 1e-14


def test_all_fourteen_and_false_mixer():
    for k in range(2, 15):
        result = audit(k)
        assert result["outcomes"] == pytest.approx([1/k]*k, abs=1e-14)
        assert result["worst"] < 1e-13
        assert result["copied_hole_fidelity"] == pytest.approx(1/k)
    raw = branches(np.eye(14))
    target = (-1.)**np.arange(14)/sqrt(14)
    assert np.linalg.norm(raw @ target)**2 == pytest.approx(1/14)
