"""Independent checks for the angular instrument, calibration and controls."""

import json

import numpy as np
import pytest

from . import port_dictionary as full
from . import port_prediction as pred
from . import port_prepare, port_report, port_twins
from .test_motion import same, saved
from .test_patch_transfer import analytic


def test_replay_and_reject():
    for name, module in (
        ("port_prepare", port_prepare),
        ("port_twins", port_twins),
        ("port_prediction", pred),
        ("port_report", port_report),
        ("port_dictionary", full),
    ):
        same(json.loads(json.dumps(module.make())), saved(name))
    d = saved("port_patch")["teams"]["T"]["calibration"]
    d[0] = d[1]
    with pytest.raises(np.linalg.LinAlgError):
        full.certificate(d, True)


def test_full_rank_and_control():
    whole = saved("port_dictionary")
    score = saved("patch_report")
    assert score["large_sample_failure"] < 1.6e-15
    for name, team in whole["teams"].items():
        assert team["max_budget"] < 0.000053
        for k in ("coherent_certificate", "certificate"):
            proof = team[k]
            assert 1000 * proof["numerator"] < proof["denominator"]
        r = score["six"][name]
        assert r["peer_count"] == 280 and r["peer_error"] < 1.4e-9
        assert r["free_count"] == 432 and r["free_error"] < 6e-7
    assert np.diff(score["free_V_at_13"])[0] < -0.384
    a, b = [np.array(x["map"]) for x in whole["teams"].values()]
    assert np.linalg.norm(a @ b - np.eye(36)) < 1e-8


def test_four_cuts_from_free_gates():
    u = analytic()
    last = u[3] @ u[5] @ u[5]
    end = last[2]
    data = saved("port_prediction")
    alt = saved("port_twins")["launches"]
    for label, (a, b) in (saved("port_prepare")["launches"] | alt).items():
        x = np.r_[np.array(a) + 1j * np.array(b), np.zeros(4)]
        x /= np.linalg.norm(x)
        w = np.array(
            [(end[-1].conjugate() * (end @ g.conj().T) * (g @ x)).real for g in u[:4]]
        )
        for t in data["teams"].values():
            path = t["paths"][label]
            assert np.all(
                abs(w[:, :5] / w[0].sum() - path["contributions"]) < path["error"]
            )
        for p in [1, -1]:
            z = x.copy()
            z[-1] = p
            for i, k in enumerate([0, 1, 2, 3, 6, 13]):
                v = u[k % 5] @ np.linalg.matrix_power(u[5], k // 5) @ z
                prob = (
                    np.array(
                        saved("port_checks")["free"][label][int(p == -1)][i], float
                    )
                    / 2**66
                )
                assert abs(prob - abs(v) ** 2 / 2).max() < pred.EPS / 2


def test_endpoint_design_and_signed_moments():
    g = port_prepare.GRAM
    for name, x, y, q in port_prepare.targets():
        a, b = port_prepare.weights(x), port_prepare.weights(y, q)
        c = pred.path(a, b)
        words = np.vstack([np.zeros(3), np.eye(3), [-1, 1, 0]])
        loc = c @ words
        gap = c @ np.diag(words @ g @ words.T) - np.diag(loc @ g @ loc.T)
        assert max(abs(gap[0]), abs(gap[-1] - q)) < 1e-13
        if name == "bend":
            assert np.max(abs(gap)) < 1e-13
            assert min(loc.sum(axis=1)) > 0.16 and max(loc.sum(axis=1)) < 0.84
            assert (
                np.linalg.svd(
                    np.diff(loc, axis=0) @ np.linalg.cholesky(g), compute_uv=False
                )[-1]
                > 0.105
            )
    # Real rows and the idle phase row have a common blind direction
    # for the former alone. Its normalization does not supply its sign.
    ph = saved("port_phase")
    report = saved("port_report")
    for team in "PT":
        matrix = pred.signed(ph["teams"][team]["basis"]).T
        b = np.delete(matrix, 1, axis=0)
        last = np.r_[-b[0, 5:], b[0, :5]]
        assert np.linalg.norm(last - matrix[1]) < 1e-8
        assert abs(b @ last).max() < 1e-8
        r = report["teams"][team]
        assert max(abs(np.array(r["self"]["bend"]))) < 0.00001
        assert r["self"]["extra"][-1] > 0.0999
        assert r["bend_velocity_least"] > 0.00079
        assert r["bend_charge_steps_least"] > 0.0079
        assert r["max_charge_centre_bound"] < 0.001
        assert r["pair_max_error"] < 0.000041
        assert r["direction_max_error"] < 4.3e-7


def test_binary_phase_rule():
    # Directly sum the two outcomes for each reference phase.
    rng = np.random.default_rng(751)
    for _ in range(5):
        u, v = rng.normal(size=(2, 3)) + 1j * rng.normal(size=(2, 3))
        u /= 4 * np.linalg.norm(u)
        v /= 4 * np.linalg.norm(v)
        for t in (1, 1j):
            true = sum(s * np.linalg.norm(u + s * t * v) ** 2 / 4 for s in (1, -1))
            assert abs(true - (np.vdot(v, u) / t).real) < 1e-14
    theta = np.arange(12) * np.pi / 6
    w1 = sum(k * np.sin(k * theta) for k in range(1, 6)) / 4
    w2 = (
        sum(2 * k * k * np.cos(k * theta) for k in range(1, 6)) + 36 * np.cos(6 * theta)
    ) / 8
    assert abs(abs(w1).sum() - pred.ANGLE) < 1e-13
    for k in range(6):
        assert abs(w1 @ np.sin(k * theta) - 1.5 * k) < 1e-12
        assert abs(w2 @ np.cos(k * theta) - 1.5 * k * k) < 1e-12
