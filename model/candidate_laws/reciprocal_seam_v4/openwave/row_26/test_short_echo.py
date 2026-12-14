"""Two contacts with distinct partners. A path with one hop reverses the contrast."""

import numpy as np

from . import one_visit


def test_all_routes_on_three_holders():
    eye = np.eye(27)

    def swap(i, j):
        return eye[np.arange(27).reshape(3, 3, 3).swapaxes(i, j).ravel()]

    def turn(i, j):
        return (eye + 1j * swap(i, j)) / (1 + 1j)

    # Replace holder 0. The old tag's three possibilities are summed
    # incoherently. The other holders may be correlated with each other.
    odd = (eye - swap(1, 2)) / 2
    for onward in (0, 1):
        u = turn(onward, 2) @ turn(0, 1)
        for out in (onward, 2):
            effect = np.zeros((27, 27), complex)
            for basis in one_visit.bases():
                for ray in basis.T:
                    start = np.kron(ray[:, None], np.eye(9))
                    end = swap(0, out) @ start
                    amplitude = end.conj().T @ u @ start
                    effect += np.kron(np.eye(3), amplitude.conj().T @ amplitude) / 12
            same = (onward == 0) == (out == onward)
            target = (5 * eye + 3 * odd) if same else (7 * eye - 3 * odd)
            np.testing.assert_allclose(12 * effect, target, atol=1e-13, rtol=0)


def echoes(z):
    # Full guide. Trace the old colour of 290 into an unread column label.
    old = z.reshape(9, 3, 27, -1)
    rates = np.zeros(3)
    for basis in one_visit.bases():
        for ray in basis.T:
            start = np.einsum("ijkn,a->iakjn", old, ray).reshape((3,) * 6 + (-1,))
            for first, reads in [(1, [(0, 0), (2, 2)]), (0, [(1, 2)])]:
                x = start
                for layer in (first, 1 - first):
                    for site in range(layer, 5, 2):
                        x = (x + 1j * x.swapaxes(site, site + 1)) / (1 + 1j)
                for index, receiver in reads:
                    hit = np.tensordot(ray.conj(), x, axes=(0, receiver))
                    rates[index] += np.sum(abs(hit) ** 2) / 12
    return 4 * rates - 5 / 3


def inferred(z):
    x = z.reshape((3,) * 6 + (-1,))
    o, m, i = [np.sum(abs(x - x.swapaxes(j, j + 1)) ** 2) / 4 for j in range(3)]
    return [o, (o + m) / 2, (o + i) / 2]


def test_two_live_layers():
    # Order: AB to 288, BA to 290, AB to 290. The last two paths see
    # a second partner already turned on 01 or 34 respectively.
    for name, z in one_visit.tables():
        if name != "unmoved_marker_at_288":
            np.testing.assert_allclose(echoes(z), inferred(z), atol=1e-13, rtol=0)

    # Nonstationary inputs with identical link rates and opposite phases.
    for sign in (-1, 1):
        z = np.zeros((729, 1), complex)
        z[[3**4, 3**2], 0] = np.array([1, sign * 1j]) / np.sqrt(2)
        np.testing.assert_allclose(inferred(z), 1 / 4, atol=1e-13, rtol=0)
        actual = [1 / 4, (3 + 2 * sign) / 8, (3 - 2 * sign) / 8]
        np.testing.assert_allclose(echoes(z), actual, atol=1e-13, rtol=0)
