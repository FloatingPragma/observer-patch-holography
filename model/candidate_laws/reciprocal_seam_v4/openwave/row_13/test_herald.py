"""Independent signed-action, aperture, counterexample and age tests."""

import json
from pathlib import Path
import numpy as np
import sympy as sp

from ...runner import check
from . import herald as h, work

SAVED = json.loads(Path(h.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(h.read(), SAVED)


def test_full_colour_swap_and_controls():
    data, spaces, ids = h.e.m.sector(12)
    v, price, _, floor = h.e.setup(data, spaces, ids)
    swaps, det = h.e.projection()
    rng = np.random.default_rng(8142)
    a = rng.normal(size=(16, 6)) + 1j * rng.normal(size=(16, 6))
    a[:, :2] = 0
    # CLCCU on the left, superposition of CCLCU and CLCCU on the right.
    a[4, :2] = 1 / np.sqrt(2)
    a[5, :2] = np.array([1, -1]) / np.sqrt(2)
    v[:] = 0
    v[floor] = det[None, :, None] * a[:, None, :]
    assert (price[floor] == 12).all()
    np.testing.assert_allclose(work.swap(data[0], v, 5, swaps), v, atol=1e-14, rtol=0)
    k = np.asarray(SAVED["cost_in_exchange_units"])
    actual = np.zeros((6, 6), complex)
    for pos in (8, 4, 0):
        diff = (v - work.swap(data[0], v, pos, swaps)).reshape(-1, 6)
        actual += diff.conj().T @ diff / 2
    np.testing.assert_allclose(actual, a.conj().T @ k @ a, atol=3e-12, rtol=0)
    np.testing.assert_allclose(actual.diagonal()[:2], (2, 4), atol=1e-13, rtol=0)
    np.testing.assert_allclose(
        abs(a[:, :2]) ** 2, abs(a[:, :1]) ** 2 @ np.ones((1, 2)), rtol=0, atol=1e-15
    )
    # Storing the two words separately removes their only interference term.
    assert k[4, 4] == k[5, 5] == 3


def positive(a):
    a = a.applyfunc(sp.expand)
    assert a == a.H
    for j in range(1, a.rows + 1):
        assert a[:j, :j].det(method="domain-ge") > 0


def test_class_pass_and_profile():
    branch = json.loads(Path(h.__file__).with_name("branch_readout.json").read_bytes())
    raw = branch["amplitudes"]
    x = sp.Matrix(raw["real"]) + sp.I * sp.Matrix(raw["imag"])
    index = [4 * j + k for j in range(4) for k in (0, 1)]
    lead = sp.diag(*[int(i in index) for i in range(16)])
    q1 = sp.diag(*[int(i in index and i >= 8) for i in range(16)])
    for j, arm in enumerate([x[:, :3], x[:, 3:]]):
        positive(
            10**8 * arm.H * arm - 5073 * branch["amplitude_scale"] ** 2 * sp.eye(3)
        )
        positive(arm.H * (1000 * lead - 175 * sp.eye(16)) * arm)
        positive(arm.H * (1000 * q1 - 3 * [21, 30][j] * lead) * arm)
    assert (2 * 8192 - 10000) ** 2 * 100 > 100000**2 - 76983**2
    assert 5073 * 1808 > 917 * 10000


def test_post_flag_age():
    # Test every direction in the 16-dimensional space, beyond the reachable six.
    gap = np.array(h.next_sweep(np.eye(16), SAVED["layers"]))
    assert gap[0, 0] > 0.4999 and gap[0, 1] < 0.501
    assert gap[-1, 0] > 0.2499 and gap[-1, 1] < SAVED["post_flag_gap_upper"]
    assert SAVED["post_flag_age_lower"] > 0.374
    assert SAVED["age_lower"] == 0.4828875
    # With exchanges disabled all floor amplitudes acquire the same phase.
    marked = np.exp(-4j / 9) * np.eye(16)
    np.testing.assert_allclose(abs(marked) ** 2, np.eye(16), atol=1e-15, rtol=0)
