"""One regional modular comparison on the Level 4 survey reference."""

import numpy as np
from flint import arb, ctx

from . import survey_kernel as survey


ID = np.eye(27)
S12, S23, S13 = (
    ID.reshape((3,) * 6).swapaxes(i, j).reshape(27, 27)
    for i, j in ((0, 1), (1, 2), (0, 2))
)
R = S23 @ S12
T = (ID + 1j * S23) / (1 + 1j)
Q = (ID - S23) / 2 + T.conj().T @ (ID - S12) @ T
C = (3 * ID - S12 - S23 - S13) / 2
SIX_SYM = ID + R + R.T + S12 + S23 + S13


def test_stationary_extra_match():
    with ctx.workprec(160):
        beta = survey.calibration()[2]
        k = arb(3).sqrt() / 2
        levels = [arb(0), 3 / arb(2) - k, 3 / arb(2) + k, arb(3)]
        weights = [
            n * (-beta * q).exp() for n, q in zip((10, 8, 8, 1), levels, strict=True)
        ]
        _, low, high, alt = (v / sum(weights) for v in weights)
        p = (low + high) / 2 + alt
        d = k * (high - low)
        # Required stationary wall reading is <P13> + d >= 0.
        assert (p + d) / 2 < arb("-.02493")
        _, centre, far = survey.reference()[1]
        assert far + d > arb(".02739")
        assert (far - p) / 2 > arb(".03863")
        assert p - centre > arb(".01788")
        step = 2 * arb.pi() / (3 * beta * levels[1])
        assert arb("2.73287") < step < arb("2.73289")


def test_coherent_threshold_and_modular_step():
    assert np.array_equal(Q, C + 0.5j * (R - R.T))
    beta = float(survey.calibration()[2])
    rho = np.trace(survey.full_reference("B").reshape(27, 3, 27, 3), axis1=1, axis2=3)
    values, basis = np.linalg.eigh(Q)
    assert np.count_nonzero(values < 1.5) == 18
    flag = basis[:, :18] @ basis[:, :18].conj().T
    weights = np.exp(-beta * values)
    sigma = (basis * (weights / weights.sum())) @ basis.conj().T
    assert np.linalg.norm(rho - sigma) > 0.01
    got = flag @ rho @ flag + (ID - flag) @ rho @ (ID - flag)
    np.testing.assert_allclose(got, sigma, atol=1e-12, rtol=0)
    # Equality up to one phase in each block, hence all within-block effects.
    step = 2 * np.pi / (3 * beta * (1.5 - np.sqrt(3) / 2))
    flow = (basis * np.exp(-1j * beta * step * values)) @ basis.conj().T
    for block, start in ((flag, 0), (ID - flag, 1.5 + np.sqrt(3) / 2)):
        z = np.exp(-1j * beta * step * start) * (
            1 if start == 0 else np.exp(-2j * np.pi / 3)
        )
        np.testing.assert_allclose(flow @ block, z * R.T @ block, atol=1e-12)


def test_active_colour_records():
    # Triples 122, 212, 221 in one-based colours.
    marker = ID[:, [4, 10, 12]]
    root = np.exp(2j * np.pi / 3)
    sym = marker @ np.ones(3) / np.sqrt(3)
    low = marker @ np.array([1, root, root.conjugate()]) / np.sqrt(3)
    np.testing.assert_allclose(Q @ low, (1.5 - np.sqrt(3) / 2) * low, atol=1e-14)

    def current(x):
        return np.linalg.norm((T @ x)[::3]) ** 2 - np.linalg.norm(x[::3]) ** 2

    contrasts = []
    plus, minus = (sym + low) / np.sqrt(2), (sym - low) / np.sqrt(2)
    for _ in range(3):
        contrasts.append(current(plus) - current(minus))
        plus, minus = R @ plus, R @ minus
    r = 1 / np.sqrt(3)
    np.testing.assert_allclose(
        contrasts, [-r, (r - 1) / 2, (1 + r) / 2], atol=1e-14, rtol=0
    )


def test_one_unrestricted_pass_or_current_detects_mixed_coherence():
    # 216 tr(E_low X E_sym X E_high S13), in powers of the cube root.
    # All intermediate components are small exact Gaussian integers.
    for indices in np.indices((3,) * 3):
        n = np.diag((indices.ravel() == 0).astype(int))
        turns = [
            (ID + 1j * s) / (1 + 1j) for s in (S12, S23, S13) if (n @ s - s @ n).any()
        ]
        for x in [n, *(t.conj().T @ n @ t - n for t in turns)]:
            y = 2 * x
            coeff = np.zeros(3, complex)
            for a, left in enumerate((ID, R, R.T)):
                for b, right in enumerate((ID, R, R.T)):
                    coeff[(b - a) % 3] += (left @ y @ SIX_SYM @ y @ right @ S13).trace()
            assert not coeff.imag.any()
            u, v = coeff.real[:2] - coeff.real[2]
            assert u * u - u * v + v * v == (120 if x is n else 180) ** 2
