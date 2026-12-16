"""Independent neutral comparison and terminal fringe controls."""

import json
import numpy as np
from . import fringe_source as f
from ..row_23 import neutral_stress


def test_finite_lotteries():
    saved = json.loads(f.OUT.read_bytes())
    actual = f.report()
    assert saved["manifest"] == actual["manifest"]
    for key in ("rate_weights", "response", "gain_per_contrast", "normalized_weights"):
        np.testing.assert_allclose(actual[key], saved[key], rtol=0, atol=1e-7)
    assert actual["singular_values"][-1] > 0.00038
    assert max(actual["gain_per_contrast"]) < 2849
    impulses = f.directions()
    si = actual["silent"]
    for arm in si + [actual["held"]]:
        w = np.array(arm["signed_lottery"])
        assert abs(w).sum() <= 1 + 1e-14
        dx = np.einsum("i,ijk->jk", w, impulses)
        for sign in (-1, 1):
            assert np.linalg.eigvalsh(f.cp.cb.ID / 20 + sign * dx / 2).min() > 0
        c, b, q = arm["predicted"]
        assert abs(q - 2 * c - 4 * b) < 1e-12
        for op, y in zip(
            neutral_stress.frame(1)[0], (0, b, b + c, b + c, b, 0), strict=True
        ):
            assert abs(np.vdot(op, dx) - y) < 1e-12
        np.testing.assert_allclose(arm["direct"], arm["predicted"], rtol=0, atol=1e-12)
    for arm in si:
        assert max(map(abs, arm["phase"])) < 1e-12 and arm["min_magnitude"] > 0.0011
        assert min(map(abs, arm["magnitude_change"])) > 0.00068
        assert arm["direct"][-1] > 0.00026
    assert abs(actual["held"]["direct"][-1] + 1 / 8192) < 1e-14


def test_phases_alone_and_lost_coherence():
    rates = f.rates()
    blank, matrix = f.response(rates)
    np.testing.assert_allclose(
        rates[:, 0] + rates[:, 2], rates[:, 1] + rates[:, 3], rtol=0, atol=1e-12
    )
    armed = f.invisible(matrix)
    assert np.linalg.norm(matrix[2:] @ armed) < 1e-15
    # A fixed complex gain for each arm is divided out by that arm's blank.
    c = np.einsum("i,kij->kj", f.DEC, rates)
    gain = np.array([0.93 + 0.02j, 0.7 - 0.1j])
    delta = (c[:, ::2] - c[:, 1::2]) * gain[:, None]
    np.testing.assert_allclose(
        f.unpack(delta / (gain * blank)[:, None]), matrix, rtol=0, atol=1e-12
    )
    # A recorded turn removes both quadratures. No normalized estimator exists.
    data = json.loads(f.tp.OUT.read_bytes())
    for p in f.EDGES:
        null = np.tile(data["trials"][p]["dephased"], (4, 1))
        assert np.linalg.norm(f.DEC @ null) < 1e-16
