"""Independent channel and label controls for the actual booked crossing."""

import json
from math import log

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.coupled import electric_audit
from model.candidate_laws.reciprocal_seam.electric import swap_term

from . import measure as m

Q = [1, 1, 1, 0, -3]


def test_record_and_other_endpoint():
    assert m.record() == json.loads((m.HERE / "record.json").read_bytes())
    p = json.loads(m.PANEL.read_bytes())
    x = p["by_receiver_load"]["2"]["example"]
    x["right"][3] *= -1
    with pytest.raises(AssertionError):
        m.validate(p)


def entropy(x):
    return -sum(v * log(v) for v in np.linalg.eigvalsh(x) if v > 1e-14)


@pytest.mark.parametrize("rest", [0, 6])
def test_exact_pair_and_purifying_link(rest):
    # Distinct receiver records must give orthogonal electric tags.
    stamps = [swap_term(i, rest).flux for i in range(1, 6)]
    assert len(set(stamps)) == 3
    psi = np.zeros((5, 5, 3))
    for i, f in enumerate(stamps):
        psi[i, i, sorted(set(stamps)).index(f)] = 1 / np.sqrt(5)
    pair = psi.reshape(25, 3)
    h = log(5) - 3 * log(3) / 5
    assert entropy(pair @ pair.T) == pytest.approx(h)
    assert entropy(pair.T @ pair) == pytest.approx(h)
    assert entropy(np.outer(pair, pair)) == pytest.approx(0)
    np.testing.assert_allclose(np.einsum("ijf,kjf->ik", psi, psi), np.eye(5) / 5)
    np.testing.assert_allclose(np.einsum("ijf,ikf->jk", psi, psi), np.eye(5) / 5)


def test_joint_detector_and_dephasing():
    charts, words = electric_audit.operator_state_tables()
    blades = np.array(
        [np.asarray(b.evalf(), complex) for _, b in electric_audit.probe_blades()]
    )
    identity = np.eye(5).ravel()
    phi = np.diag([1, 1, 1, 0, 0]).ravel() / np.sqrt(3)
    c = np.outer(phi, phi)
    _, weights = m.weights()
    for chart, rest in [(charts[30], 0), (charts[31], 6)]:
        # Explicitly book both legs. Sum over terminal electric records.
        shifts = np.empty((5, 5), int)
        for i in range(5):
            out = swap_term(i + 1, rest)
            for k in range(5):
                shifts[k, i] = swap_term(out.left, k + 1, out.flux).flux
        assert np.array_equal(shifts, np.subtract.outer(Q, Q))
        measured = np.zeros((25, 25), complex)
        gram = np.zeros_like(measured)
        for k, u in enumerate(chart.conj().T @ words[1:25:2] @ chart):
            b = sum(
                float(m.opening.real(w).mid) * v
                for w, v in zip(weights[k], blades, strict=True)
            )
            x = np.outer(1j * b.ravel(), identity)
            effect = (x + x.conj().T) / 10
            for sign, unit in ((1, u), (-1, u.conj().T)):
                for t in np.unique(shifts):
                    channels = np.kron(np.where(shifts == t, unit, 0), np.eye(5))
                    measured += sign * channels.conj().T @ effect @ channels / 12
            proj = np.zeros((5, 5), complex)
            proj[:3, :3] = (u[:3, :3] - np.eye(3)) / (np.exp(1j * np.pi / 6) - 1)
            gram += np.outer(proj.ravel(), proj.ravel().conj()) / 12
        np.testing.assert_allclose(measured, (c - gram) / 5, atol=1e-12)
        assert np.linalg.eigvalsh(measured - 2 * c / 15).max() < 1e-12
        # The same return statistic survives loss of coherence across charges.
        bell = np.outer(identity, identity) / 5
        tags = np.repeat(Q, 5)
        unread = bell * (tags[:, None] == tags)
        sharp = np.diag(np.diag(unread))
        for r in (bell, unread):
            assert abs(np.trace(measured @ r) - 0.08) < 1e-12
        np.testing.assert_array_equal(np.diag(sharp), np.diag(bell))
        assert np.trace(measured @ sharp).real <= (2 / 15) * (0.6 / 3) + 1e-14


def test_entropy_bound_at_both_equality_cases():
    # The uniform and biased cases both saturate the analytic inequality.
    for t in (0, 0.05, 0.99, 1, 1.5, 2, 3, 8, 100):
        p = np.square([t, 1, 1]) / (t * t + 2)
        f = np.sqrt(p).sum() ** 2 / 3
        excess = entropy(np.diag(p)) - (log(3) - 3 * log(2) * (1 - f))
        if t in (1, 2):
            assert abs(excess) < 1e-12
        else:
            assert excess > 0


def test_density_required_if_only_the_triplet_supplies_area():
    from fractions import Fraction as F

    result = json.loads((m.HERE / "record.json").read_bytes())
    lo, hi = [F(q, 10**9) for q in result["colour"]]
    # ln 3 = 2 atanh(1/2). Bound the positive tail geometrically.
    approx = sum(F(1, 4**n * (2 * n + 1)) for n in range(24))
    upper = approx + F(4, 3 * 4**24 * 49)
    unit = F("1.6309682414") / 4
    assert lo * approx > F("0.6560") > unit
    assert hi * upper / 2 < F("0.3306") < unit
    assert F("0.61667") < unit / (hi * upper) < unit / (lo * approx) < F("0.62156")
    assert unit - hi * upper / 2 > F("0.07714")
