"""A separate construction of the controls, local charge and joint return."""

import json
from fractions import Fraction as Q

import numpy as np

from model.candidate_laws.reciprocal_seam.coupled import electric_audit

from . import measure as m


def test_saved():
    assert m.record() == json.loads((m.HERE / "record.json").read_bytes())


def test_blind_charge_and_visible_return():
    charts, trials = electric_audit.operator_state_tables()
    words = charts[30].conj().T @ trials @ charts[30]
    charge = np.diag([1, 1, 1, 0, -3])
    fixed = np.flatnonzero(
        np.linalg.norm(words @ charge - charge @ words, axis=(1, 2)) < 1e-12
    )
    rec = json.loads((m.HERE / "record.json").read_bytes())
    np.testing.assert_array_equal(fixed, rec["charge_preserving_trials"])
    selected = words[[a for a, b in m.WORDS]]
    for word in selected:
        np.testing.assert_allclose(word.conj().T @ charge @ word, charge, atol=1e-12)
    eye = np.eye(3)
    u = selected[:, :3, :3]
    comm = [np.kron(v, eye) - np.kron(eye, v.T) for v in u]
    for n, d in enumerate([5, 2, 1], 1):
        assert np.linalg.matrix_rank(np.concatenate(comm[:n]), tol=1e-10) == 9 - d
    # The first two axes share an untouched line. Adding the third removes it.
    maps = np.exp(1j * np.pi / 6) * eye - u
    _, _, vh = np.linalg.svd(np.concatenate(maps[:2]))
    line = vh[-1].conj()
    assert np.linalg.norm(maps[:2] @ line) < 1e-12
    assert np.linalg.norm(maps[2] @ line) > 0.1
    # The extra multiplicity in this control really is invisible.
    spectator = np.diag([1, -1])
    for word in u:
        a, b = np.kron(word, np.eye(2)), np.kron(eye, spectator)
        np.testing.assert_allclose(a @ b, b @ a)
    blades = np.array(
        [np.array(b.evalf(), complex) for _, b in electric_audit.probe_blades()]
    )
    probs = electric_audit.held_pointers(selected, blades)
    raw = json.loads(m.PANEL.read_bytes())
    c = np.array(raw["counts"])
    total = c[..., 0].sum(axis=(1, 2))
    fraction = c[..., 1] / c[..., 0]
    observed = np.tensordot(total / total.sum(), fraction, axes=1)
    for i, row in enumerate(rec["comparisons"]):
        k = (i + 1) % 3
        w = np.array(row["weights"])
        pred = w @ (probs[i] - probs[k])[rec["blades"]]
        lo, hi = row["expected_billionths"]
        assert lo < pred * 1e9 < hi
        score = w @ (observed[i] - observed[k])[rec["blades"]]
        assert abs(score - float(Q(row["contrast"]))) < 1e-12
        assert abs(score - pred) < row["radius_millionths"] / 1e6 < score
