"""Binary detector checks, known spectra, and analytic witness cross-checks."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import schur

from ...runner import check
from . import spread as s

DATA = json.loads(Path(s.__file__).with_suffix(".json").read_bytes())
RELEASE = json.loads(Path(s.escape.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(s.read(), DATA)
    check(s.certify(DATA["return_trillionths"]), DATA["bounds"])
    with pytest.raises(ValueError, match="Five"):
        s.certify(DATA["return_trillionths"][:-1])


def test_independent_port_probabilities_and_error():
    rng = np.random.default_rng(292)
    basis = np.eye(6)
    combinations_at_launch = [
        (basis[i] + z * basis[j]) / np.sqrt(2)
        for i, j in combinations(range(6), 2)
        for z in (1, 1j)
    ]
    inputs = np.vstack([basis, combinations_at_launch])
    for a, bank, cap in zip(
        s.memory.moments(RELEASE)[1:], DATA["return_trillionths"], s.CAPS, strict=True
    ):
        # Arbitrary output basis, including an unknown phase at each stop.
        left, _ = np.linalg.qr(rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6)))
        ports = np.linalg.norm(inputs @ (left @ a).T, axis=1) ** 2
        np.testing.assert_allclose(
            ports, np.asarray(bank) / s.UNIT, atol=5.1e-13, rtol=0
        )
        errors = float(s.ERROR) * rng.choice([-1, 1], len(ports))
        p = ports + errors
        form = np.diag(p[:6]).astype(complex)
        for k, (i, j) in enumerate(combinations(range(6), 2)):
            mid = (p[i] + p[j]) / 2
            form[i, j] = p[6 + 2 * k] - mid + 1j * (mid - p[7 + 2 * k])
            form[j, i] = form[i, j].conjugate()
        assert np.linalg.norm(form - a.conj().T @ a, 2) < float(s.RESERVE)
        assert np.linalg.eigvalsh(form)[-1] < (cap / 1000) ** 2


def test_known_line_and_cyclic_clock():
    v = np.eye(36)[:, :6]
    step = np.roll(np.eye(36), 6, axis=0)
    bank = [
        s.escape.tomography(v.T @ np.linalg.matrix_power(step, j) @ v)
        for j in range(1, 6)
    ]
    check(s.certify(bank), DATA["bounds"])
    np.testing.assert_array_equal(np.linalg.matrix_power(step, 6) @ v, v)
    # Perfectly sharp phase on every input contradicts the observations.
    stationary = [
        s.escape.tomography(np.eye(6) * np.exp(0.41j * j)) for j in range(1, 6)
    ]
    with pytest.raises(ValueError, match="uniform"):
        s.certify(stationary)


def test_one_coherent_return_can_fool_basis_inputs():
    # The first four delays vanish on a five-position clock. At the fifth,
    # use a contraction that is large only on the uniform launch.
    matrix = np.full((6, 6), 0.03 / 6)
    bank = [[0] * 36 for _ in range(4)] + [s.escape.tomography(matrix)]
    assert max(bank[-1][:6]) / s.UNIT < (0.022) ** 2 - float(s.RESERVE)
    with pytest.raises(ValueError, match="uniform"):
        s.certify(bank)


def test_polynomial_identities():
    x = np.linspace(-np.pi, np.pi, 1001)
    z = np.exp(1j * x)
    arc, phase = s.coefficients()

    def value(coeffs):
        return float(coeffs[0]) + 2 * sum(
            float(c) * (z**k).real for k, c in enumerate(coeffs[1:], 1)
        )

    raw = (np.cos(x) - 0.81) * abs(2 + 4 * z + 5 * z**2 + 4 * z**3 + 2 * z**4) ** 2
    np.testing.assert_allclose(value(arc), raw, atol=1e-13, rtol=0)
    w = np.sin(x / 2) ** 2
    lower = 4 * w + 4 * w**2 / 3 + 32 * w**3 / 45 + 16 * w**4 / 35 + 512 * w**5 / 1575
    np.testing.assert_allclose(value(phase), lower, atol=1e-13, rtol=0)
    assert np.all(lower <= x**2 + 1e-13)


def test_conditional_spread_in_both_completions():
    # Spectrum and weights can differ beyond the measured delays.
    v, gates, _ = s.memory.completions(s.memory.moments(RELEASE))
    for u in gates:
        form, modes = schur(u, output="complex")
        assert np.linalg.norm(np.triu(form, 1)) < 1e-12
        angles = np.angle(np.diag(form))
        projection = modes.conj().T @ v
        for centre in np.linspace(-np.pi, np.pi, 51):
            distance = abs(np.angle(np.exp(1j * (angles - centre))))

            def restrict(diagonal):
                return np.linalg.eigvalsh(
                    projection.conj().T @ (diagonal[:, None] * projection)
                )

            assert restrict(distance <= 0.5)[-1] < 0.456
            assert restrict(distance < np.pi / 5)[0] > 0.0077
            assert restrict((distance / 4) ** 2)[0] > 0.3787**2
