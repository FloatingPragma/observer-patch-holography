"""Check the finite calibration using the full three-dimensional launch space."""

import json
from itertools import combinations

import numpy as np

from . import beam_blank as b
from .test_motion import same, saved


def effect(v):
    m, x, y, z = v
    return np.array([[0, 0, 0], [0, m + z, x - 1j * y], [0, x + 1j * y, m - z]])


def launch(v):
    a = effect(np.array(v) / 2)
    a[0, 0] = 1 - v[0]
    assert np.linalg.eigvalsh(a)[0] > -1e-14
    return a


def test_centres_and_conditioning():
    r = saved("beam_blank")
    same(b.make(), r)
    bank = b.bank(json.loads(b.INPUTS[0].read_bytes()))
    effects = {key: effect(x) for key, x in bank.items()}
    eye = np.eye(3)
    op = np.vstack([np.kron(eye, H) - np.kron(H.T, eye) for H in effects.values()])
    assert np.linalg.matrix_rank(op, tol=1e-9) == 7
    centre = np.diag([0, 1, 1])
    assert np.max(abs(op @ centre.ravel())) < 1e-14
    p = r["matched_click_probability"]
    X = launch(b.BLANK)
    tau = effects["24@5"]
    np.testing.assert_allclose(
        np.linalg.eigvalsh(tau), [0, *r["fifth_active_spectrum"]], atol=1e-14
    )
    for k, g in r["controls"].items():
        c = launch(g["click_word"])
        e = launch(g["empty_word"])
        np.testing.assert_allclose(p * c + (1 - p) * e, X, atol=1e-15, rtol=0)
        for prefix, rho in [("click", c), ("empty", e)]:
            for key, t in g[prefix + "_conditioned"].items():
                assert abs(np.trace(effects[key] @ rho) - t) < 1e-14
        if "unchanged" in k:
            assert abs(np.trace(tau @ (c - e))) < 1e-14
            assert abs(np.trace(centre @ (c - e))) > 0.1

    def diff(key, H):
        c = r["controls"][key]
        return np.trace(H @ (launch(c["click_word"]) - launch(c["empty_word"]))).real

    for name, k, H in [
        ("fifth", "fifth_max", tau),
        ("centre", "fifth_max", centre),
        ("centre_if_fifth_independent", "unchanged_fifth_max", centre),
    ]:
        assert (
            abs(
                diff(k, H) * r["minimum_reader_range_nats"][name]
                - r["gap_required_nats"]
            )
            < 1e-12
        )
    assert abs(diff("independent", tau)) < 1e-14


def test_minimum_and_resolution():
    bank = b.bank(json.loads(b.INPUTS[0].read_bytes()))
    record = saved("beam_blank")
    selection = record["one_extra_joint_frequency"]
    total = sum(
        w * effect(bank[k])
        for w, k in zip(selection["probabilities"], selection["settings"], strict=True)
    )
    np.testing.assert_allclose(
        total * selection["multiplier"], np.diag([0, 1, 1]), atol=1e-14
    )
    for panel in combinations(bank, 3):
        B = np.stack([bank[k] for k in panel])
        assert np.linalg.matrix_rank(np.vstack([B, b.TARGET]), tol=1e-10) == 4
    for arm, ctrl in record["controls"].items():
        x = np.array(ctrl["click_word"])
        m = ctrl["click_conditioned"]["24@3"] / bank["24@3"][0]
        assert abs(m - x[0]) < 0.000363
        if "unchanged" in arm:
            assert abs(m - 0.5) > 0.09


def test_held_variation():
    data = saved("beam_blank")
    r = data["held_same_delay"]
    assert r["24@5"][0] == r["24@5"][1]
    assert np.diff(r["02@18"])[0] > 0.0165
    assert np.diff(r["45@14"])[0] < -0.0139
    p = data["matched_click_probability"]
    for key in ("unchanged_fifth_min", "unchanged_fifth_max"):
        # A change in the count mixture with the conditional laws kept
        # fixed changes m. A fixed neutral marginal must change a conditional.
        record = data["controls"][key]
        a, b_ = record["click_word"][0], record["empty_word"][0]
        u = 1e-5
        assert abs((p + u) * a + (1 - p - u) * b_ - 0.5) > 1e-6
        altered = ((1 - p) * b_ - u * a) / (1 - p - u)
        assert abs((p + u) * a + (1 - p - u) * altered - 0.5) < 1e-15
        assert abs(altered - b_) > 1e-6
