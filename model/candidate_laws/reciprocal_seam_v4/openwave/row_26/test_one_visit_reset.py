"""Test the blank and the repeat directly on all six holders."""

import numpy as np

from . import one_visit as a, six_radii as s


def reset_reading(z):
    # Replace 290 by an independent uniform colour. Keep the old colour
    # and the blank draw as separate unread labels on the columns.
    blank = np.eye(3) / np.sqrt(3)
    x = np.einsum("abc,ij->aicbj", z.reshape(9, 3, -1), blank).reshape(729, -1)
    for edge in (0, 2, 4):
        x = (x + 1j * x[s.SWAP[edge]]) / (1 + 1j)

    def project(v, ray):
        p = np.outer(ray, ray.conj())
        return np.einsum("ij,ajk->aik", p, v.reshape(9, 3, -1)).reshape(729, -1)

    repeat = 0
    for basis in a.bases():
        for ray in basis.T:
            y = project(x, ray)
            for edge in (1, 3):
                y = (y + 1j * y[s.SWAP[edge]]) / (1 + 1j)
            repeat += np.sum(abs(project(y, ray)) ** 2) / 4
    return 3 - 4 * repeat


def test_reset_and_chiral_control():
    def link_rates(z):
        return [np.sum(abs(z - z[s.SWAP[j]]) ** 2) / 4 for j in (0, 1)]

    stationary = dict(a.tables())
    del stationary["unmoved_marker_at_288"]
    for z in stationary.values():
        o, m = link_rates(z)
        np.testing.assert_allclose(
            reset_reading(z), 1 / 6 + (o + m) / 4, atol=1e-14, rtol=0
        )
    np.testing.assert_allclose(
        reset_reading(a.three() / np.sqrt(12)), 5 / 12, atol=1e-14, rtol=0
    )

    # Opposite phase windings agree on both links but break reflection symmetry.
    wave = np.zeros((729, 1), complex)
    wave[3 ** (5 - np.array(a.RING)), 0] = np.exp(
        1j * np.pi * np.arange(6) / 3
    ) / np.sqrt(6)
    for sign, z in [(1, wave), (-1, wave.conj())]:
        np.testing.assert_allclose(link_rates(z), [1 / 12, 1 / 4], atol=1e-14, rtol=0)
        np.testing.assert_allclose(
            reset_reading(z), 1 / 4 + sign * np.sqrt(3) / 48, atol=1e-14, rtol=0
        )
