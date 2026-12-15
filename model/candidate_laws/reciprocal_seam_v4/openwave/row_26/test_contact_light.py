"""Independent finite gate and action checks on all three preparations."""

import json
import numpy as np
from scipy.linalg import expm, expm_frechet
from scipy.special import roots_hermitenorm

from . import contact_light as light
from . import return_clock as rc


def release():
    homes, edges, _ = rc.registration()
    s = rc.Sector(edges, dict(zip(homes, (1, 2, 3, 0), strict=True)), (0, 0, 0))
    words = [tuple(w[s.owners.index(i)] for i in homes) for w in s.words]
    indices = [words.index(w[:v] + (0,) + w[v:]) for v in range(4) for w in rc.ORDERS]
    u = np.eye(24)[:, indices[-6:]]
    for j in range(7):
        u = expm(-1j * s._generator(s.layers[j % 3])) @ u
    h = s._generator(s.layers[1])
    field = np.diag(np.asarray(s.fluxes)[:, 1])
    return u, h, field


def compare(e, h, field):
    chi = 1 / 108
    i = np.eye(len(h))
    generator = h + chi * (2 * e * field + e * e * i)
    derivative = field + e * i
    u, d = expm_frechet(-1j * generator, -2j * chi * derivative)
    transfer = u.conj().T @ field @ u - field
    memory = 1j * u.conj().T @ d / (2 * chi) - derivative
    return np.array([transfer, memory])


def test_action_sensitivity():
    data = json.loads(light.OUT.read_text())
    assert data == light.report()
    u, h, field = release()
    rho = np.array([u @ rc.weight(z) @ u.conj().T for z in rc.ARMS.values()])
    sharp = np.einsum("ij,kji->k", compare(0, h, field)[0], rho)
    y, p = roots_hermitenorm(16)
    shots = {}
    for e in (-1, 0, 1, 3, 5):
        mean = sum(
            weight * compare(e + x * 18**0.5, h, field)
            for x, weight in zip(y, p, strict=True)
        ) / sum(p)
        shots[e] = np.einsum("aij,kji->ka", mean, rho)
    for i, name in enumerate(rc.ARMS):
        info = data["arms"][name]
        assert abs(sharp[i] - info["sharp_native_transfer"]) < 1e-13
        result = shots[0][i]
        assert abs(result[0] - info["joint_terminal"]) < 1e-13
        assert abs(result[1] - info["joint_integrated"]) < 1e-13
        pres = [(shots[b - 1][i, 1] - shots[b + 1][i, 1]) / 18 for b in (0, 4)]
        np.testing.assert_allclose(
            pres, info["P0_signed_at_bias_0_4"], atol=2e-14, rtol=0
        )


def test_no_matter_current_or_no_transverse_pilot():
    _, h, field = release()
    held = np.diag(np.diag(h))
    assert np.max(abs(compare(4, held, field))) < 2e-14
    # A common shift only on an inactive link must not change either GH response.
    spectators = np.diag([2] * 6 + [1] * 6 + [3] * 6 + [2] * 6)
    # Select a nonuniform scalar on the actual connected components.
    loc = np.arange(len(h))
    partner = np.argmin(h, axis=1)
    phase = np.diag(spectators)
    common = np.diag(phase[np.minimum(loc, partner)])
    assert np.linalg.norm(h @ common - common @ h) == 0
    np.testing.assert_allclose(
        compare(0, h + common, field), compare(0, h, field), atol=2e-14
    )
