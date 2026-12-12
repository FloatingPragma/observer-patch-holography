"""Exact replay and a separate finite field control."""

import json
import numpy as np
import pytest
from model.candidate_laws.reciprocal_seam.openwave.row_28.joint_cut import measure as m


def test_replay():
    assert m.record() == json.loads((m.HERE / "record.json").read_text())
    # Reverse a single witness orientation. Conservation and rank must be checked.
    cut, _ = m.boundary()
    cut[0][:2] = cut[0][1::-1]
    with pytest.raises(AssertionError):
        m.block(cut)


def test_field_control():
    cut, _ = m.boundary()
    cols, n, _ = m.routes.survey.restore()
    edges = sorted({e for col in cols for e in col})
    c = np.array([[col.get(e, 0) for col in cols] for e in edges])
    k = c * np.sqrt(6 / np.array(n))
    # Reflecting perimeter of the panel, for a control only.
    kept = k[c.sum(1) == 0]
    w, u = np.linalg.eigh(kept.T @ kept)
    assert abs(w[0]) < 1e-12 and w[1] > 0 and w[-1] <= 9
    b = np.array(
        [
            (1 if x < y else -1) * k[edges.index(tuple(sorted((x, y))))]
            for x, y, s, f in cut
        ]
    )
    q = b @ u[:, 1:]
    cov = 9 * (q / np.sqrt(w[1:] * (1 - w[1:] / 36))) @ q.T
    assert np.linalg.matrix_rank(cov) == 2
    assert np.allclose(cov @ np.ones(3), 0)

    def entropy(delta):
        m2 = delta @ np.linalg.pinv(cov) @ delta
        x, h = np.polynomial.hermite.hermgauss(64)
        return m2, h @ np.logaddexp(0, -m2 / 2 - np.sqrt(2 * m2) * x) / (
            2 * np.sqrt(np.pi)
        )

    m2, s = entropy(np.array([3, 0, -3]))
    assert 62208 / 15433 < m2 * m2 < 11696 / 625
    assert 0.155300195 < s < 0.269911785
    # Loss of resolving power if the detector sees only the common total.
    assert np.isclose(entropy(np.zeros(3))[1], np.log(2) / 2)
