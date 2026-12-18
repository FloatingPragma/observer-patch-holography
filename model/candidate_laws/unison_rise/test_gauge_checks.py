"""Conditional port identities and controls that can break them."""

from itertools import product

import numpy as np
import pytest

from . import gauge_checks as g


def test_quiet_and_all_words():
    record = g.audit()
    assert record["intervals"] == 37
    assert (
        record["receipts"]["home"]["active_sha256"]
        == record["receipts"]["relay"]["active_sha256"]
    )
    assert record["ordering"]["placements"] == 4 * 81 * 38
    assert record["ordering"]["return_triggers"] == 24
    assert record["ordering"]["triggered"] == 78
    assert record["conditional"]["active_signs"] == 8206
    assert record["conditional"]["seal_signs"] == 1280
    assert record["conditional"]["moves"] == 10592
    assert record["conditional"]["return_triggers"] == 2155
    assert record["conditional"]["max_probability_error"] < 1e-11
    assert record["algebra"]["brackets_checked"] == 66
    assert record["algebra"]["inner_rotations"] == 60
    assert record["frames"]["unmatched_analyzer_max_shift"] > 0.25
    assert record["probes"]["settings"] == 74
    assert record["probes"]["max_mean_error"] < 1e-11
    assert record["sharp"] == dict(
        load_units=75,
        pair_by_tensor=5625,
        sign_units=102,
        probe_units=6,
        minus_twist_fidelity=0,
        minus_reset_fidelity=0,
    )


def test_disjoint_contacts_and_overlapping_control():
    # On two distinct retained factors, arbitrary local frame changes
    # commute exactly as maps, even for a correlated input. A pulse on the
    # same factor cannot in general be moved across a change of load.
    A = g.active
    U = A.equal(0.37)
    for i, j, k, m in product(range(3), repeat=4):
        left = np.kron(A.R[i, j] @ U, A.EYE)
        right = np.kron(A.EYE, A.R[k, m])
        g._same(left @ right, right @ left)
    pulse = g.ports.pulse(4, 0.93)
    frame = A.R[2, 1]
    assert np.linalg.norm(frame @ pulse - pulse @ frame) > 0.1
    # Keeping the same physical pulse after a rechart requires conjugation.
    g._same(frame @ pulse, (frame @ pulse @ frame.conj().T) @ frame)


def test_changed_phase_sign_and_bad_trigger(monkeypatch):
    orig = g.active.equal
    with monkeypatch.context() as m:
        m.setattr(g.active, "equal", lambda t: orig(-t))
        with pytest.raises(AssertionError, match="failed hand identity"):
            g.ordered([0.73])
    log, _, hands, _, lab = g.receive.load("quiet")
    surface, du, _, _, wave = g.receive.laboratory(log, lab)
    angles, _ = g.phases(surface, du, wave)
    with np.load(g.receive.ROOT / "quiet" / "lab.npz", allow_pickle=False) as book:
        signs, seal = book["hand"], book["seal"]
    t, i = np.argwhere(hands != 0)[0]
    signs[t, i] = 0
    with pytest.raises(ValueError, match="incorrect sign trigger"):
        g.replay(log, signs, seal, angles)
