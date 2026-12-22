from itertools import product

import numpy as np

from .measure import RAYS, local_success


def test_one_sided_measurement_is_uniform_average_and_dominates_a_pure_peer():
    rng = np.random.default_rng(71071)
    action, _ = np.linalg.qr(rng.normal(size=(36, 9)) + 1j*rng.normal(size=(36, 9)))
    target = np.eye(6)[:, :3]
    for site, ray, other in product((0, 1), RAYS, RAYS):
        p = local_success(action, target, site, ray, np.eye(3))
        q = local_success(action, target, site, ray, other[:, None])
        assert 1 - q <= 3 * (1 - p) + 1e-12
        vector = np.kron(ray, other) if site == 0 else np.kron(other, ray)
        state = (action @ vector).reshape(6, 6)
        reduced = state @ state.conj().T if site == 0 else state.T @ state.conj()
        np.testing.assert_allclose(q, np.vdot(target @ ray, reduced @ (target @ ray)).real, atol=1e-12)


def test_six_local_passes_lose_power_with_a_pure_spectator():
    embedding = np.eye(36)[:, [6*i+j for i in range(3) for j in range(3)]]
    control = embedding.copy()
    control[:, 4] *= -1
    target = np.eye(6)[:, :3]
    for site, pilot in product((0, 1), RAYS):
        np.testing.assert_allclose(local_success(control, target, site, pilot, np.eye(3)[:, :1]), 1.)
    assert min(local_success(control, target, 0, pilot, np.eye(3)) for pilot in RAYS) < .98
