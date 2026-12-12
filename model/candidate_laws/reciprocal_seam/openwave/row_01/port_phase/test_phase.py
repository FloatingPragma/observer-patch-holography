"""Exact frame check and independent controls for the port phase inference."""

import json

import numpy as np
import pytest
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_01.port_phase import measure as m


def test_replay():
    actual = m.compare(m.inputs())
    assert json.loads(json.dumps(actual)) == json.loads(
        (m.HERE / "record.json").read_text()
    )
    assert len(actual["panels"]) == 4
    for panel in actual["panels"].values():
        for chart, angle, index in (("native", 0.7, 7), ("weak", 0.1, 1)):
            assert panel[chart] == {
                "face_phase_over_pi": [angle] * 20,
                "sum_in_turns": index,
            }
    values = [c["link_by_herald"] for c in actual["controls"].values()]
    assert min(abs(a - b) for a, b in zip(*values[:2], strict=True)) > 0.13
    assert values[-1][0] == values[-1][1]


def test_exact_oriented_faces():
    """Verify the two orientations and the cosine of twice the phase symbolically."""
    v, w = m.prior.oriented_cell_frames()
    r = sp.sqrt(5)
    norm2 = (5 - r) / 2
    faces = json.loads((m.HERE / "record.json").read_text())["faces"]
    for chart, sign, frame in (("native", -1, v), ("weak", 1, w)):
        h = sign / r
        for tri in faces[chart]:
            for i, j in m.boundary(tri):
                assert sp.expand(w[:, i].dot(w[:, j]) - h * norm2) == 0
            assert frame[:, tri].det() > 0
            det = w[:, tri].det()
            assert det > 0
            assert sp.expand(det**2 - norm2**3 * (1 - 3 * h**2 + 2 * h**3)) == 0
        a = (1 + 3 * h) ** 2
        b = 1 - 3 * h**2 + 2 * h**3
        assert sp.simplify((a - b) / (a + b) - (1 + sign * r) / 4) == 0


def test_signed_cross_term_with_complex_input():
    negative, gates, _ = m.prior.pulses()
    x = np.array([2j, 1 + 2j]) / 3
    # Form the two arms directly, without the stored return decoder.
    arms = gates @ x
    panel = (1 + (arms.conj() @ arms.T).real) / 2
    matrix, overlap = m.recover(panel)
    vectors = negative @ x
    m.prior.close(matrix, vectors.conj() @ vectors.T)
    for f in m.surfaces(overlap).values():
        reverse = [(i, k, j) for i, j, k in f]
        m.prior.close(m.triples(matrix, reverse), m.triples(matrix, f).conj())
    signs = np.arange(24) ^ 1
    reversed_signs, _ = m.recover(panel[np.ix_(signs, signs)])
    m.prior.close(reversed_signs, matrix.conj())
    assert np.max(abs(matrix.imag)) > 0.1


def test_which_path_and_missing_sign_fail():
    with pytest.raises(ValueError, match="missing reference"):
        m.recover(np.full((24, 24), 0.5))
    with pytest.raises(ValueError, match="probability panel"):
        m.recover(np.ones((12, 12)))
    bad = np.array(m.inputs()["herald"]["4"]["return_law"])
    bad[1, 2] += 0.0001
    with pytest.raises(ValueError, match="reverse order"):
        m.recover(bad)
