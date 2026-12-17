"""Rebuild the measurements from complete v5 words, transported fluxes and public records."""

import json
from math import log

import numpy as np
import pytest

from . import fork as f
from . import fork_bounds as proof
from . import fork_trials as trial


def test_records():
    assert len(f.registration()["views"]) == 28
    assert np.max(abs(f.primary() - 1 / 8)) < 1e-14
    assert proof.report() == json.loads(proof.OUT.read_bytes())


def held(table):
    p = table[:, 1].sum(axis=0)
    n = np.arange(1, len(table) + 1) @ table.sum(axis=1)
    return np.vstack([p, n, [0, 1, 0, 1], table[1:4].reshape(6, 4)])


@pytest.mark.parametrize(
    ("tag", "key"), [(5, "strict_negative"), (1, "supplied_positive")]
)
def test_clock_predictions_and_interference(tag, key):
    info = json.loads(proof.OUT.read_bytes())[key]
    ex = f.release(tag)
    e = f.sender(ex)
    assert np.linalg.norm(e - info["E_joint_00_01_10_11"], np.inf) < 4e-12
    table = f.first_receipts(ex, 512)
    assert np.max(abs(table.sum(axis=(0, 1)) - 1)) < 3e-14
    assert np.max(abs(table[:4] - info["through_four_C_D"])) < 1e-12
    target = held(table)
    assert np.max(abs(target[0] - info["eventual_D_probability"])) < 1e-12
    assert np.max(abs(target[1] - info["mean_local_first_count"])) < 1e-12
    # E, C and D can each identify all three independent changes.
    c = np.vstack((np.ones(4), table[1:4, 0]))
    d = np.vstack((np.ones(4), table[1:4, 1]))
    assert np.max(abs(np.linalg.det([e, c, d]) - info["det_E_C_D"])) < 1e-12
    assert np.max(abs(np.array(info["x_from_C"]) @ c - [0, 1, 0, 1])) < 3e-12
    for weights in np.eye(4):
        assert np.max(abs(trial.forecast(info, e @ weights) - target @ weights)) < 1e-12
    marked = f.sender(ex, erase=True)
    assert np.max(np.ptp(marked, axis=1)) < 1e-14
    assert np.max(abs(marked - e)) > 0.05


@pytest.mark.parametrize(
    ("tag", "key"), [(5, "strict_negative"), (1, "supplied_positive")]
)
def test_the_missing_record(tag, key):
    info = json.loads(proof.OUT.read_bytes())[key]
    table = f.first_receipts(f.release(tag), 512)
    estimates = held(table)
    tangent = np.array(info["unit_x_shift_at_fixed_D_and_count"])
    assert abs(tangent.sum()) < 3e-12
    assert np.max(abs(estimates[:3] @ tangent - [0, 0, 1])) < 5e-12
    assert np.max(abs(table[0] @ tangent)) < 2e-12
    assert (
        abs(table[1, 1] @ tangent - info["D_second_response_at_fixed_D_and_count"])
        < 2e-12
    )
    assert table[1, 1] @ tangent < -0.025
    obs = np.vstack((np.ones(4), estimates[[0, 1, 4]]))
    assert (
        np.max(abs(np.array(info["x_from_one_D_count_D2"]) @ obs - [0, 1, 0, 1]))
        < 1e-11
    )
    assert min(0.25 - 0.02 * abs(tangent)) > 0

    def entropy(t):
        a, b, c, d = 0.25 + t * tangent
        return -sum(v * log(v) for v in (a + c, b, d))

    assert abs((entropy(1e-6) - entropy(-1e-6)) / 2e-6 - log(2)) < 2e-8


def test_sampled_banks():
    receipt = json.loads(trial.OUT.read_bytes())
    # Verify the saved measurements even when the random sampler version changes.
    assert receipt["seed"] == trial.SEED and receipt["copies_per_bank"] == trial.N
    ex = f.release()
    info = json.loads(proof.OUT.read_bytes())["strict_negative"]
    weights = trial.cohorts(info)
    exact = held(f.first_receipts(ex, 512))
    assert receipt["cohorts"].keys() == weights.keys()
    for name, w in weights.items():
        obs = receipt["cohorts"][name]
        assert abs(sum(w) - 1) < 1e-12 and min(w) > 0
        assert np.max(abs(obs["ABCD"] - w)) < 1e-12
        e = np.array(obs["E_counts"]) / trial.N
        ar = np.array(obs["C_D_counts_through_last_hit"]) / trial.N
        assert e.sum() == ar.sum() == 1 and min(e) > 0 and ar.min() >= 0
        measured = np.r_[
            ar[:, 1].sum(),
            np.arange(1, len(ar) + 1) @ ar.sum(axis=1),
            obs["BD_occupied"] / trial.N,
            ar[1:4].ravel(),
        ]
        predicted = trial.forecast(info, e)
        assert np.max(abs(predicted - obs["predicted"])) < 1e-10
        assert np.max(abs(measured - obs["observed"])) < 1e-10
        eps = 4 / trial.N**0.5
        assert np.max(abs(e - f.sender(ex) @ w)) < eps
        ranges = np.ones(9)
        ranges[1] = 511
        assert np.all(abs(measured - exact @ w) < ranges * eps)
        assert np.max(abs(measured - predicted)) < 0.004
    assert (
        abs(
            receipt["cohorts"]["fixed_high"]["observed"][4]
            - receipt["cohorts"]["fixed_low"]["observed"][4]
        )
        > 4 * eps
    )
