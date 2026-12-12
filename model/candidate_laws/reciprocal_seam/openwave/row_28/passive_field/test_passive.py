"""Check the exact boxes against independent reductions and controls."""

from fractions import Fraction as Q
import json

import numpy as np
import pytest

from . import measure as m


def test_record():
    assert m.record() == json.loads((m.HERE / "record.json").read_bytes())


def test_two_boundary_conditions():
    # Finite Neumann controls. Neither is assumed to be the unsurveyed exterior.
    cols, n, _ = m.routes.survey.restore()
    rec = m.record()
    values = []
    for size in [7, len(cols)]:
        seams = sorted({e for c in cols[:size] for e in c})
        incidence = np.array([[c.get(e, 0) for c in cols[:size]] for e in seams])
        z = incidence[incidence.sum(axis=1) == 0] * np.sqrt(6 / np.array(n[:size]))
        g = z.T @ z
        for matrix, reading in zip((g, g @ g), rec["moments"], strict=True):
            np.testing.assert_allclose(
                matrix[:2, :2].ravel(), [float(Q(x)) for x in reading]
            )
        d, v = np.linalg.eigh(g)
        assert abs(d[0]) < 1e-12 and d[1] > 0 and d[-1] < 9
        omega = np.sqrt(d[1:] * (1 - d[1:] / 36))
        x, y = (v[:2, 1:] / omega) @ v[:2, 1:].T, (v[:2, 1:] * omega) @ v[:2, 1:].T
        u = np.array([1, -1]) / np.sqrt(2)
        # Invert the two-flux block before restricting, independent of the
        # Schur complement used in the proof.
        score = (u @ x @ u) / (u @ np.linalg.inv(y) @ u)
        lo, hi = map(Q, rec["four_nu_squared"])
        assert float(lo) < score < float(hi)
        values.append(score)
    assert abs(values[1] - values[0]) > 0.01


def test_uniform_difference_and_extra_factor():
    # A contrast which is an exact normal mode has zero quantum entropy.
    _, _, m1, _, _, cost = m.local()
    with pytest.raises(AssertionError):
        m.bound(m1, m1 * m1, cost)
    # Spectral control. Two equal thermal frequencies give degeneracy
    # among excited levels. The top line is still simple.
    single = np.array([0.8 * 0.2**k for k in range(10)])
    spectrum = np.sort(np.kron(single, single))[::-1]
    assert spectrum[0] > spectrum[1] == spectrum[2]
    flat = np.kron(spectrum, [0.5, 0.5])
    assert flat[0] == flat[1]
