"""Independent checks of preparation, saturation, phase, ordering and clock ambiguity."""

import json
import math
from collections import Counter
from itertools import permutations

import numpy as np
import pytest
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.gravity import (
    shift as s,
)


@pytest.fixture(scope="module")
def results():
    a = json.loads(json.dumps(s.result()))
    assert a == json.loads((s.HERE / "receipt.json").read_text())
    return a


def test_charged_primary_and_matched_laws():
    for reverse in (False, True):
        banks = []
        for k in [1, 2, 3]:
            word = s.opening(k, reverse)
            rows = [
                tuple(5 if w == 5 else perm[w - 1] for w in word)
                for perm in permutations((1, 2, 3))
            ]
            assert all(
                tuple(s.law.Q[w] for w in row) == (-3, 1, 1, 1, 1) for row in rows
            )
            banks.append(rows)
        for i in range(5):
            assert (
                len(
                    {tuple(sorted(Counter(row[i] for row in b).items())) for b in banks}
                )
                == 1
            )
        if not reverse:
            for j in range(4):
                assert Counter(r[j : j + 2] for r in banks[0]) == Counter(
                    r[j : j + 2] for r in banks[2]
                )
            assert Counter(r[1:3] for r in banks[0]) != Counter(
                r[1:3] for r in banks[1]
            )


def test_both_ordinary_traces_and_phase(results):
    for d, dir_name in enumerate(("forward", "reverse")):
        for row in results["registered"][2 * d : 2 * d + 2]:
            assert row["blank"][2] == 4
            for k in range(1, 4):
                m, _, stops, work = s.native(
                    k, bool(d), [tuple(a) for a in row["edges"]]
                )
                assert m == 4 + d
                first = next(step for step in stops if step[3] > 1e-10)
                assert first[0] == 9 + d
                assert first[3] == pytest.approx(results["hop"] ** 8, abs=1e-12)
                assert (first[-1] - first[-2]) / 2 == pytest.approx(
                    results[dir_name][k - 1][0][4], abs=1e-12
                )
                if not d:
                    assert work == pytest.approx(
                        3 * math.pi / 2 * (1 - results["equality_scale"] * int(k != 3))
                    )


def test_ceiling_gain_control(results):
    k = results["exchange_work_derivative"]
    assert k * results["entropy_per_work_at_one_third"] == pytest.approx(math.log(2))
    r = np.array([0.4, 0.4, 0.2])

    def s3(p):
        q = np.repeat(p / 6, 6)
        return -q @ np.log(q)

    for v in [np.array([-1, 1, 0]), np.array([0, -1, 1])]:
        h = 1e-5
        ds = (s3(r + h * v) - s3(r - h * v)) / (2 * h)
        assert ds == pytest.approx(math.log(2) * v[-1], abs=1e-8)
        for t in [-0.1, 0, 0.1]:
            p = r + t * v
            val = s3(p) - math.log(2) * p[-1]
            assert val == pytest.approx(math.log(15) - p @ np.log(p / r))
    # A direct control changing X=Z into X=Y keeps work but changes the return.
    assert abs(results["forward"][0][0][3] - results["forward"][1][0][3]) > 0.014


def test_two_visit_inverse_and_reverse(results):
    q = np.array(results["forward"])[:, :, 3].T
    A = q[:, 1:] - q[:, 0:1]
    assert np.linalg.det(A) < -0.00075
    for d in A:
        null = np.array([d[1], -d[0]])
        assert abs(d @ null) < 1e-18 and abs(null[1]) > 0.01
    r = np.array(results["reverse"])[:, :, 3].T
    for trial in results["two_readings"]["held"]:
        a, b = np.diff(trial["paired_counts"], axis=2).squeeze() / s.SHOTS
        x = np.linalg.solve(A, a - q[:, 0])
        goal = np.array(trial["weights"], float)
        goal /= goal.sum()
        assert np.all(abs(x - goal[1:]) < results["two_readings"]["component_errors"])
        prediction = r @ np.r_[1 - x.sum(), x]
        trials = np.array(trial["reverse_forecasts_and_limits"])
        assert np.max(abs(prediction - trials[:, 0])) < 1e-11
        assert np.all(abs(b - prediction) < trials[:, 1])


def test_null_is_not_loss_of_joint_access(results):
    h = results["hop"]
    assert results["family_risk_upper"] < 1e-12
    assert all(
        abs(data[0][0] - h**8) < 1e-12
        for direction in ["forward", "reverse"]
        for data in results[direction]
    )
    assert abs(results["decimal_crossing"][0][3]) < 1e-10
    assert abs(results["decimal_crossing"][0][4]) > 0.006
    for trial in results["samples"]:
        p = float(s.F(trial["p"]))
        a, b = trial["forward_reverse"]
        assert b["detected_visit"] == 4
        assert a["detected_visit"] == 4 + int(p == float(s.DECIMAL))
        assert trial["p_inferred"][0] <= p <= trial["p_inferred"][1]
        for direction in (a, b):
            assert abs(direction["counts"][0][0] / s.SHOTS - h**8) < s.EPS
