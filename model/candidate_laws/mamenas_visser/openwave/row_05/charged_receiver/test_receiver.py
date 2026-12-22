"""Distinguish emission into a clear recipient from arrival of the charged specimen."""

import numpy as np

from . import measure as m


def test_clear_stock_with_an_entangled_external_reference():
    rng = np.random.default_rng(52819)
    clear = rng.normal(size=(3, 4)) + 1j * rng.normal(size=(3, 4))
    clear /= np.linalg.norm(clear)
    currents = []
    for hand in (1, -1):
        donor = np.array([1, hand * 1j, 0]) / np.sqrt(2)
        full = np.zeros((6, 6, 4), complex)
        full[3:, :3, :] = np.einsum("a,bc->abc", donor, clear)
        reads = []
        for h, sign in enumerate((1, -1)):
            rot = sum(m.law.seam_kraus((0, 1), m.law.CONTRAST_RANGE[h]))
            branch = np.einsum(
                "ia,jb,abk->ijk", rot, rot, (full + sign * full.swapaxes(0, 1)) / 2
            )
            for land in (0, 1):
                block = (
                    branch[:3, 3:, :].transpose(1, 0, 2) if land else branch[3:, :3, :]
                )
                a = block.reshape(3, -1)
                clearref = a.T @ a.conj()
                assert abs(np.trace(clearref) - 0.25) < 3e-13
                reads.append(clearref)
        currents.append(reads)
    np.testing.assert_allclose(currents[0], currents[1], atol=3e-13)


def test_geographical_signal_follows_the_charge_in_native_contact():
    u = np.kron(np.r_[[0] * 3, [1, 0, 0]], np.r_[[0, 1, 0], [0] * 3])
    axes = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    banks = m.contact(u, (0, 1), axes, np.eye(3), True)
    for arm, gain in (("native", 0), ("stock_swap", 0), ("orbital_transfer", 0.5)):
        panel = banks[arm][0, 2].sum(axis=0)
        t = panel.sum()
        expected = panel[1].sum(axis=1) + panel[2].sum(axis=0)
        assert abs(np.dot([-1, 0, 1], expected) / t - gain) < 3e-13
