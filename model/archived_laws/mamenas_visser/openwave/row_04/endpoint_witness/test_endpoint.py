from fractions import Fraction

import numpy as np

from .measure import (
    FOURIER, IDENTITY, OCCUPIED, SINGLET, catalogue_check, complementary_returns,
    first_active_contact, phase_gate, port_readings, rotated,
)


def test_first_active_contact_uses_native_booking():
    assert first_active_contact() == Fraction(1, 18)


def test_scalar_sector_reflection_is_detectable_on_the_release():
    first = np.diag([1, 0, 0, 0, 0, 0])
    host = np.diag([1, 1, 1, 0, 0, 0]) / 3
    actual = port_readings(rotated(np.kron(first, host), IDENTITY - 2 * SINGLET))
    np.testing.assert_allclose(actual, [187 / 243, 178 / 243], rtol=0, atol=1e-13)
    assert max(actual) < 5 / 6
    for row in catalogue_check():
        assert row["native"] == row["smooth"]
        assert row["native"] != row["reflection"]


def test_both_classical_bases_certify_even_with_leakage():
    target = IDENTITY[:, OCCUPIED]
    events = []
    for local in (np.eye(3), FOURIER):
        basis = np.kron(local, local)
        columns = np.column_stack([
            np.kron(target @ v, v.conj()) for v in basis.T
        ])
        events.append(columns @ columns.conj().T)
    choi = target.ravel() / 3
    np.testing.assert_allclose(events[0] @ events[1], np.outer(choi, choi.conj()), atol=1e-12)
    change = phase_gate(np.pi) @ target
    np.testing.assert_allclose(complementary_returns(change, target).mean(axis=1), [19 / 27] * 2)
    outside = IDENTITY[:, [6 * i + j for i in range(3, 6) for j in range(3, 6)]]
    np.testing.assert_allclose(complementary_returns(outside, target), 0)
