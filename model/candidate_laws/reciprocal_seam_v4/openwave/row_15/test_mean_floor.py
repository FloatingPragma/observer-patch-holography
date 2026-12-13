"""Check the interpolation independently and test a stationary control."""

import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import mean_floor as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_minorant():
    j = np.arange(m.N)
    grid = 2 * np.pi * j / m.N
    k = j[1:]
    fourier = np.fft.fft(grid) / m.N
    c = (1j + (m.N - k) * fourier[1:]) / m.N
    assert np.all(np.array(DATA["modulus_upper"]) / m.UNIT > abs(c))
    assert DATA["constant_lower"] / m.UNIT < grid.mean()
    phase = np.exp(1j * np.outer(grid, k))
    np.testing.assert_allclose(grid.mean() + 2 * (phase @ c).real, grid, atol=1e-12)
    np.testing.assert_allclose(
        2 * (phase @ (1j * k * c)).real, [1 - m.N] + [1] * (m.N - 1), atol=1e-10
    )
    x = np.linspace(0, 2 * np.pi, 3001)
    assert min(x - grid.mean() - 2 * (np.exp(1j * np.outer(x, k)) @ c).real) > -1e-12


def test_all_and_stationary():
    check(m.read(), DATA)
    assert DATA["results"]["all"]["minimum_radians"] > 2.3689
    assert DATA["results"]["neutral"]["minimum_radians"] > 2.6092
    assert DATA["results"]["positive"]["minimum_radians"] > 2.5847
    z = np.ones((m.N - 1, 1, 1), dtype=int) * m.UNIT
    # A single occupied stationary line can have zero excitation.
    base, c = m.coefficients()
    assert m.bounds(z, 0 * z, base, c)["minimum_radians"] <= 0
    # Twenty-one equally spaced modes attain the constant term for equal weights.
    assert (
        0
        < np.pi * (m.N - 1) / m.N - m.bounds(0 * z, 0 * z, base, c)["minimum_radians"]
        < 1e-5
    )


def test_unrelated_unitary_lifts():
    rng = np.random.default_rng(76)
    n = 3
    q, _ = np.linalg.qr(rng.normal(size=(35, n)) + 1j * rng.normal(size=(35, n)))
    phases = rng.uniform(0, 2 * np.pi, len(q))
    raw = np.stack(
        [q.conj().T @ (np.exp(-1j * k * phases)[:, None] * q) for k in range(1, m.N)]
    )
    x, y = [np.rint(u * m.UNIT).astype(np.int64) for u in (raw.real, raw.imag)]
    b = m.bounds(x, y, *m.coefficients())["minimum_radians"]
    for p in phases:
        lift = (phases - p) % (2 * np.pi)
        assert np.linalg.eigvalsh(q.conj().T @ (lift[:, None] * q))[0] > b


def test_common_phase_and_control():
    n = DATA["common_ground"]
    assert (
        n["grid_lower"] - n["matrix_allowance"] - n["interpolation_allowance"]
        > n["lower_radians"]
        >= 2.627
    )
    # Independently evaluate on shifted grid points, including every midpoint.
    record = json.loads(Path(m.ports.__file__).with_suffix(".json").read_bytes())
    p = np.array(record["sweep_ports"]) * (2 / record["unit"]) - 1
    grid = 2 * np.pi * np.arange(m.N) / m.N
    k = np.arange(1, m.N)
    c = (1j + (m.N - k) * np.fft.fft(grid)[1:] / m.N) / m.N
    phases = (np.arange(n["grid_points"]) + 0.5) * (2 * np.pi / n["grid_points"])
    z = p[:, 0] + 1j * p[:, 1]
    v = np.einsum("nk,kij->nij", c.conj() * np.exp(1j * np.outer(phases, k)), z)
    assert (
        np.linalg.eigvalsh(v + v.conj().transpose(0, 2, 1)).min() + grid.mean()
        > n["lower_radians"]
    )
    # A negative direction cannot pass the positivity certificate.
    with np.testing.assert_raises(np.linalg.LinAlgError):
        m.certify_matrix(
            np.diag(np.array([1, -1], dtype=np.int64)) * m.UNIT**2,
            np.zeros((2, 2), dtype=np.int64),
        )
