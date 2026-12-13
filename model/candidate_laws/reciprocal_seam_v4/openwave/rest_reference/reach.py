"""Which generator comparisons must involve both ends of the seven-holder path?"""

import numpy as np
from scipy.linalg import expm

from . import cycle as c

POWERS = (0, -1, 1, -2, 2, -3, 3)


def coefficients(phases):
    return np.linalg.solve(np.exp(-1j * np.outer(phases, POWERS)), phases)


def trial(chart, u):
    sweep = c.sweep(chart, u)
    k = c.generator(sweep)
    theta = np.linalg.eigvalsh(k)
    coeff = coefficients(theta)
    v = np.eye(7)[:, 0]
    probs = [
        float(abs((np.linalg.matrix_power(sweep, t) @ v)[-1]) ** 2) for t in range(4)
    ]
    assert probs[:3] == [0, 0, 0] and probs[3] > 0.01
    inferred = abs(coeff[-1]) * np.sqrt(probs[3])
    # On each of four fresh preparations ask the calibrated spectral question.
    z = np.array([1, -1, 1j, -1j])
    inputs = (v[None, :] + z[:, None] * np.eye(7)[6]) / np.sqrt(2)
    means = np.einsum("ai,ij,aj->a", inputs.conj(), k, inputs).real
    pair = np.diff(means.reshape(2, 2)[:, ::-1]).reshape(-1)
    np.testing.assert_allclose(pair, [2 * k[0, 6].real, -2 * k[0, 6].imag], atol=1e-12)
    assert abs(np.linalg.norm(pair) - 2 * inferred) < 1e-12

    # Deleting just that comparison leaves an operator of bandwidth <= 5.
    cut = k.copy()
    cut[6, 0] = cut[0, 6] = 0
    short = expm(-1j * cut)
    return dict(
        offset=u,
        angles=theta.tolist(),
        last_coefficient_modulus=float(abs(coeff[-1])),
        right_end=probs,
        inferred_modulus=float(inferred),
        phase_means=means.tolist(),
        contrasts=pair.tolist(),
        cut_first_return=float(abs(short[-1, 0]) ** 2),
    )


def read(mounted=False):
    chart = c.f.wiring(mounted)
    return dict(**chart, trials=[trial(chart, u) for u in c.OFFSETS])


if __name__ == "__main__":
    c.f.cli(read, __file__)
