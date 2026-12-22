"""Gate, observed charge, phase and field controls on full settlements."""

import numpy as np
import pytest
from ..unison_induction import records
from ..unison_induction.forecast import natural
from ..unison_induction.slot import phase
from ..unison_loom.connection import Y
from .law import Crossing, receive, settle
from .release import Coil, read
from . import shuttle


@pytest.mark.parametrize("arm", list(Crossing.charges))
def test_two_contact_gate(arm):
    # Test the columns separately, including the inverse flux update.
    q = Crossing.charges[arm]
    k = 0.91
    z = -0.43
    first = np.diag(np.exp(0.25 * np.diag(Y)))[None]
    last = first @ np.diag(np.exp(k * np.diag(Y)))
    turn = np.diag(np.exp(z * np.diag(Y)))[None]
    a = (0, ())
    b = (1, ((0, -q),) if q else ())

    def splitter(matrix):
        v = phase(matrix, q)[0]
        return np.array([[1, 1j * v.conjugate()], [1j * v, 1]]) / np.sqrt(2)

    mid = np.exp(1j * np.array([q * z - (0 if arm == "idle" else natural(q)), -q * z]))
    U = splitter(first if arm == "frozen" else last) @ np.diag(mid) @ splitter(first)
    np.testing.assert_allclose(U.conj().T @ U, np.eye(2), atol=1.0e-12)
    for i, key in enumerate((a, b)):
        state = Crossing(
            np.array([2, 1]), np.array([1, 0]), np.random.default_rng(42), arm, np.array([[0, 1]])
        )
        state.psi = {key: 1 + 0j}
        state.verify()
        # 2,1 -> 1,2. The charge word at the lower end is 68.
        state.contact(
            [np.array([[0], [0], [1], [0], [0]])],
            np.array([0]),
            np.array([[68], [52]]),
            turn,
            first,
            last,
        )
        np.testing.assert_allclose([state.psi[a], state.psi[b]], U[:, i], atol=1.0e-12)


@pytest.mark.parametrize("arm", list(Crossing.charges))
def test_field_cut_and_blind_inputs(arm):
    a, b = [settle(0, 2000551, arm, fixture=Coil(f)) for f in (-3, 3)]
    for s in (a, b):
        with pytest.raises(ValueError, match="archive parameters"):
            records.receive(s, arm)
        d = receive(s, arm, (0, 6, 16))
        assert np.all(d["loads"][1] == 1)
    z, c, f, *_ = read(a, arm)
    zp, cp, fp, *_ = read(b, arm)
    assert (z, c, 6) == pytest.approx((zp, cp, fp - f))
    if arm in ("frozen", "neutral"):
        np.testing.assert_array_equal(a[2]["hand"], b[2]["hand"])
    np.testing.assert_array_equal(a[1]["lab"], b[1]["lab"])


def test_full_ordinary_settlement():
    for seed in range(41, 49):
        d = receive(settle(0, seed), "minus")
        assert (d["hands"] > 0).sum() <= 1
    with pytest.raises(ValueError, match="Level 0"):
        settle(1, 56, fixture=Coil(0))


def test_shuttle_control_and_stopping():
    rows = {}
    for mode in shuttle.MODES:
        cfg = shuttle.Shuttle(0, mode)
        rows[mode] = [shuttle.read(settle(0, seed, fixture=cfg)) for seed in (2000561, 2000562)]
    p = rows["feedback"][0]["forecast"]
    q = rows["reversed"][0]["forecast"]
    assert p[0] == pytest.approx(q[0])
    assert p[1][0] + q[1][0] == pytest.approx(1)
    assert rows["feedback"][0]["crossings"] == 7
    result = shuttle.evaluate(rows)
    assert result["bound"] == pytest.approx(0.76413319558)
    assert result["six"] < 0.2
    for panel in result["panels"].values():
        counts = panel["transfers"]
        assert panel["finished"] == counts[-1]
        for i, (tried, succeeded, _, _) in enumerate(panel["check"]):
            assert tried == sum(counts[i:])
            assert succeeded == tried - counts[i]
