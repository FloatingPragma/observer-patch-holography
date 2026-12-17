"""Direct checks against the scheduled action and archived free releases."""

import json

import numpy as np
import pytest

from . import drift_clock as d


@pytest.fixture(scope="module")
def receipt():
    return d.trial()


def test_earliest_and_withheld(receipt):
    stored = json.loads((d.beat.HERE / "drift_clock.json").read_text())
    for label in ("source", "archive_checks", "terminal"):
        assert stored[label] == receipt[label]
    assert receipt["fit"]["condition"] < 21
    assert receipt["fit"]["margin"] > 0.004
    assert receipt["unchanged_reference_error"] > 0.24
    assert receipt["sharp_vs_free"] > 0.069
    assert receipt["watched_vs_free"] > 0.202
    for branch in receipt["discrepancies"].values():
        assert branch["maximum"] < 2e-9
    for name, horizon, count in (
        ("contact_selection", 15, 341),
        ("terminal_selection", 16, 232),
    ):
        q = receipt[name]
        assert max(i[0] for i in q["choice"]) == horizon
        assert q["earlier_count"] == count and q["separation"] > 4e-5
        assert q["accepted_minimum"] > 0.001 and q["accepted_error_l1"] < 1e-8
        assert q["acceptance"] > 0.11


def test_instruments():
    _, _, _, words, F, _, steps, U = d.apparatus()
    turn = np.eye(d.N, dtype=complex)
    for m in range(4):
        if m:
            turn = steps[m - 1] @ turn
        for h in range(5):
            for level in d.LEVELS:
                observed = turn.conj().T @ np.diag(words[:, h] == level) @ turn
                inferred = d.letter(d.at(U, F, m, h), level)
                np.testing.assert_allclose(observed, inferred, atol=2e-14, rtol=0)


def test_all_modes(receipt):
    a = d.apparatus()
    U = a[-1]
    phases = np.array(receipt["phase"])
    q = d.wait_schedule(phases)
    assert np.min(q) >= 0
    residual = np.polyval(q[::-1], np.exp(1j * (phases[:, None] - phases)))
    np.testing.assert_allclose(residual, np.eye(d.N), atol=1e-10)
    for name in ("contact_selection", "terminal_selection"):
        rho = d.delivered(a, receipt[name], q)
        y, Y = np.linalg.eigh(rho)
        assert y.min() > 0.0184
        M = (Y * y ** (-1j * receipt["duration"])) @ Y.conj().T
        np.testing.assert_allclose(
            np.kron(M, M.conj()), np.kron(U, U.conj()), atol=2e-9, rtol=0
        )


def test_no_short_or_hidden_records():
    cal = d.beat.make()["panels"][0]["calibration"]
    with pytest.raises(ValueError, match="Unresolved"):
        d.recover(np.zeros((370, d.N)), cal)
    with pytest.raises(ValueError, match="Hidden"):
        d.recover(np.zeros((d.COUNT, d.N)), cal)


def test_inferred_order(receipt):
    assert len(receipt["causal"]["downsets"]) == 7
    assert len(receipt["causal"]["witnesses"]) == 6
    _, _, _, words, _, _, _, U = d.apparatus()
    assert d.comparisons(U.T, words)["link_precedence"] == [(0, 1), (2, 1), (3, 2)]
    with pytest.raises(ValueError, match="Unresolved"):
        d.comparisons(np.eye(d.N), words)


def test_seven_partial_reports(receipt):
    """Factor each registered layer without introducing extra electric waits."""
    from ...dynamics import PHASE_DENOMINATOR

    source, _, sector, _words, F, _, _, U = d.apparatus()
    order = np.argsort([r[-1] for r in source["contacts"]])
    factors = {}
    for j, k in enumerate(order):
        m = next(i for i, contacts in enumerate(d.LINKS) if k in contacts)
        e = F[:, k + 1] ** 2 / PHASE_DENOMINATOR
        H = sector._generator([j]) - np.diag(sector.electric) + np.diag(e)
        factors[k] = (
            np.exp(-1j * (2 - m) * e)[:, None]
            * d.born.expm(-1j * H)
            * np.exp(-1j * m * e)
        )
    signs = [1, 0, 2, 3]
    for cut in receipt["causal"]["downsets"]:
        v = np.eye(d.N, dtype=complex)
        for k in signs:
            if k in cut:
                v = factors[k] @ v
        for k in range(4):
            P = np.diag(F[:, k + 1])
            Q = U.conj().T @ P @ U if k in cut else P
            np.testing.assert_allclose(v.conj().T @ P @ v, Q, atol=1e-13, rtol=0)
    np.testing.assert_allclose(v, U, atol=1e-13, rtol=0)
