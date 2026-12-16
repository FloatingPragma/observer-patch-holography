"""Compare native response to the three-seat algebra and the longer guide tapes."""

from itertools import product
import json

import numpy as np

from . import current_rank as r
from ..row_28 import guide_current as current


def test_registered_selectors():
    stored = json.loads(r.OUT.read_bytes())
    assert stored == json.loads(json.dumps(r.result()))
    for sheet, marked, erase in product(
        r.w.g.registration().values(), (False, True), (False, True)
    ):
        actual = r.selector(sheet, marked, erase, native=True)
        ref = stored["erased" if erase else "marked" if marked else "coherent"]
        assert abs(actual["response"] - (0 if erase else 1)) < 1e-13
        assert abs(actual["flag"] - 0.5) < 1e-13
        for k, v in ref["joint"].items():
            assert abs(actual["joint"][k] - v) < 1e-13


def test_one_mode_and_ceiling():
    rho = np.diag([0, 0.5, 0.5])
    # First four taps saturate rank four. Rail-only taps contribute zero.
    generators = []
    for a, b in ((0, 1), (0, 2), (1, 2)):
        t = np.zeros((3, 3))
        t[b, a] = 1
        generators.extend((t + t.T, 1j * (t - t.T)))
    x, y, u, v = generators[:4]
    q, p = x - u, y - v
    turn = ((1 - 1j) * np.eye(3) + (1 + 1j) * np.eye(3)[[0, 2, 1]]) / 2
    assert np.array_equal(turn.conj().T @ q @ turn, p)
    assert np.trace(rho @ p @ q) == 1j
    assert np.trace(rho @ q @ q) == np.trace(rho @ p @ p) == 1
    assert np.trace(rho @ q @ q @ q @ q) == 2
    skew = np.array(
        [[np.trace(rho @ a @ b).imag for b in generators] for a in generators]
    )
    assert np.linalg.matrix_rank(skew) == 4
    assert not skew[-2:].any()
    spare = np.array([a[0, 1:] for a in generators])
    assert np.array_equal(skew, (spare.conj() @ spare.T).imag / 2)


def test_long_guide_distinction():
    data = r.result()
    w = current.ordered(current.tapes(max(r.STOPS)))
    lag = np.subtract.outer(r.STOPS, r.STOPS)
    skew = np.sign(lag) * w[abs(lag)].imag
    ref = np.array(data["current_skew"])
    np.testing.assert_allclose(skew, ref, rtol=0, atol=2e-14)
    assert np.array_equal(ref.T @ ref, np.eye(6) / 4)
    assert abs(30 * data["one_wing_error_floor"] ** 2 - 0.5) < 1e-13
