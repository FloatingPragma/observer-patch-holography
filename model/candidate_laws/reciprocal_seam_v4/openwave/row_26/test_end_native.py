"""Replay signed pulses and independent replacements on the full five-holder guide."""

import numpy as np

from . import end_receiver as m
from .test_contact_clock import native


def rows(site):
    return np.moveaxis(np.arange(243).reshape((3,) * 5), site, 0).reshape(3, 81)


def trials(v, gates):
    k = np.arange(3)
    rays = np.vstack(
        [np.eye(3)]
        + [np.exp(2j * np.pi * (b * k**2 + np.outer(k, k)) / 3) / np.sqrt(3) for b in k]
    )
    a, b = gates
    results = []
    for sender, base, visits in ((1, v, (a,)), (2, a @ v, (b, a))):
        # ±π/6 on the chosen sender ray. No intermediate colour measurement.
        ids = rows(sender)
        projected = np.einsum("ka,kb,bp->apk", rays, rays.conj(), base[ids])
        arms = np.empty((243, 12, 2), complex)
        arms[ids] = base[ids, None, None] + projected[..., None] * np.expm1(
            np.array([-1j, 1j]) * np.pi / 6
        )
        off = arms.reshape(243, -1)
        for j in range(len(visits) + 1):
            amp = np.einsum("ka,apks->pks", rays.conj(), off.reshape(3, 81, 12, 2))
            hit = np.sum(abs(amp) ** 2, axis=0)
            signed = hit[:, 0] - hit[:, 1]
            if j < len(visits):
                assert abs(signed).max() < 1e-13
                off = visits[j] @ off
        results.append(signed)
    for sender, receiver in ((3, 0), (0, 3)):
        # Keep the erased sender's three possible inputs as incoherent columns.
        ids = rows(sender)
        trial = np.empty((243, 12, 3), complex)
        trial[ids] = np.einsum("ka,dp->apkd", rays, v[ids])
        off = trial.reshape(243, -1)
        for j, gate in enumerate((a, b, a)):
            off = gate @ off
            amp = np.einsum(
                "sa,apkd->spkd", rays.conj(), off[rows(receiver)].reshape(3, 81, 12, 3)
            )
            hit = np.sum(abs(amp) ** 2, axis=(1, 3))
            # The first three rays form a complete basis for the uniform blank.
            blank = hit[:, :3].mean(axis=1)
            contrast = 1.5 * (np.diag(hit) - blank)
            if j < 2:
                assert abs(contrast).max() < 1e-13
        assert abs(blank.mean() - 1 / 3) < 1e-13
        results.append(contrast)
    return np.array(results)


def test_end_receipts_on_actual_columns():
    rng = np.random.default_rng(4481)
    v = rng.normal(size=243) + 1j * rng.normal(size=243)
    v /= np.linalg.norm(v)
    _, x, y = m.clock.c.score_clock.launches()
    stationary = (x + (-5 + 1j * np.sqrt(11)) * y / 6) / np.sqrt(20)
    gates = native()
    measured, _ = m.endpoint()
    reverse = m.tag(0, 3) / 1536
    for initial in (v, stationary):
        direct = trials(initial, gates)
        expected = [
            np.vdot(initial, effect @ initial) for effect in (*measured[:3], reverse)
        ]
        np.testing.assert_allclose(direct.mean(axis=1), expected, rtol=0, atol=1e-13)
        if initial is stationary:
            inferred = m.infer(*direct.mean(axis=1)[:3])
            np.testing.assert_allclose(inferred[:2], [1 / 3, 2 / 3], rtol=0, atol=1e-13)
        else:
            # Keeping just a single colour ray changes the measured response.
            assert abs(direct[:, 0] - expected).max() > 0.001
