"""Check the exact inverse bound and attainable filter on small products."""

from itertools import product

import numpy as np
import pytest

from . import law

ETA = np.sqrt(float(law.D.a)+np.sqrt(5)*float(law.D.b))


@pytest.mark.parametrize("n", [1, 2, 3, 4, 5])
def test_resolved_signs(n):
    signs = np.array(list(product((-1, 1), repeat=n)))
    w = np.prod((1+ETA*signs[:, None, :]*signs[None, :, :])/2, axis=2)
    np.testing.assert_allclose(np.abs(np.linalg.inv(w)).sum(axis=0), ETA**(-n))
    states = np.stack((np.ones(len(signs)), signs.prod(axis=1)), axis=1)/np.sqrt(len(signs))
    ordinary = np.eye(len(signs))[:, :2]
    rng = np.random.default_rng(42)
    random, _ = np.linalg.qr(rng.normal(size=states.shape)+1j*rng.normal(size=states.shape))

    for v in (states, ordinary, random):
        branches = np.sqrt(w)[:, :, None]*v
        effects = branches.conj().transpose(0, 2, 1) @ branches
        np.testing.assert_allclose(effects.sum(axis=0), np.eye(2), atol=1e-13)
        success = np.linalg.eigvalsh(effects)[:, 0]
        assert success.sum() <= 1-ETA**n+1e-12
        h = v.conj().T @ (v*signs.sum(axis=1)[:, None])
        np.testing.assert_allclose(np.einsum("s,sij->ij", signs.sum(axis=1), effects),
                                   ETA*h, atol=1e-13)
        assert ETA*np.ptp(np.linalg.eigvalsh(h))/(2*n) <= 1-success.sum()+1e-12
        if v is states:
            np.testing.assert_allclose(success, (1-ETA**n)/len(signs))
            if n > 1:
                np.testing.assert_allclose(h, 0, atol=1e-13)
        for k, p in zip(branches, success, strict=True):
            recovery = np.sqrt(p)*np.linalg.pinv(k)
            assert np.linalg.norm(recovery, ord=2) <= 1+1e-12
            np.testing.assert_allclose(recovery @ k, np.eye(2)*np.sqrt(p), atol=1e-13)
