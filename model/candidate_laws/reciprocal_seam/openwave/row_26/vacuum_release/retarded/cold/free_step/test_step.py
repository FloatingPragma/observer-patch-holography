"""Checks independent of the free-step reconstruction."""

from hashlib import sha256
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.free_step import (
    measure as f,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.release.mesh import (
    grid as kernel,
)

c = f.c


def test_isolated_uses_the_joint_quadratic_price():
    E, _ = kernel(64)
    faces = np.array([[0, 0], [-1, 2]])
    fixed = [c.V[i] + 24 * c.U[i] for i in (0, 2, 4)]
    for q, charges in ((-3, [-3, 1, 1, 1]), (1, [1, -3, 1, 1])):
        prices = []
        for face in faces:
            row = []
            for x in 3 * face + c.V:
                sites = [x, *fixed]
                gram = np.array([[c.potential(E, a, b) for b in sites] for a in sites])
                row.append(charges @ gram @ charges / 108)
            prices.append(row)
        np.testing.assert_allclose(
            f.isolated(E, faces, q),
            np.roll(prices, 1, axis=1) - prices,
            atol=1e-15,
            rtol=0,
        )


def test_current_from_two_amplitudes():
    # An explicit dressed pair in the no-extra-flux sector. The earlier location
    # has the higher price. A positive extra wait must give a positive current.
    h = np.array([[0.5, -0.5], [-0.5, 0.5]])
    y = np.diag([0.0, 1.0])
    v = 1j * (h @ y - y @ h)
    k = np.array([[0.1, -0.3]])
    dk = np.array([[0.2, 0.45]])
    delta = 0.23
    w = np.zeros((1, 1, 6))
    w[0, 0, 0] = 0.5
    a, b = np.ones((1, 6)), np.full((1, 6), 0.19j)
    drift, slope = f.velocity((a, b), w, k, dk, delta)
    u = c.D1[0]

    def current(t):
        state = np.exp(-1j * np.array([delta, (0.0)]))
        state[1] *= np.exp(1j * (u @ (k[0] + t * dk[0]) + t * 0.19))
        return u * (state.conj() @ v @ state).real / 2

    np.testing.assert_allclose(drift[0], current(0), atol=1e-15, rtol=0)
    eps = 1e-5
    np.testing.assert_allclose(
        slope[0], (current(eps) - current(-eps)) / (2 * eps), atol=2e-11, rtol=0
    )


def test_saved_comparison():
    data = json.loads(f.RESULT.read_bytes())
    assert (
        sha256((c.HERE / "readings.json").read_bytes()).hexdigest()
        == data["cold_sha256"]
    )
    assert len(data["rows"]) == 48
    for row in data["rows"]:
        assert row["parked_inward"] > 0
        assert (
            max(row[k] for k in ("inward_step", "inward_centered", "inward_retuned"))
            < 0
        )
        assert abs(row["inward_centered"] / row["inward_step"] - 1) < 0.01
