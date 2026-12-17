"""Recompute stationary replies by evolving the two unresolved signal sectors."""

from fractions import Fraction as F
from math import acosh, sqrt

import numpy as np

from . import meetings, reply_positions, sky_replies
from .test_motion import same, saved


def independent(fork, sender, target):
    # Each equal-charge contact is (1-i)/2 I + (1+i)/2 swap.
    # Keep the unanswered and answered contributions separately.
    # This computation never enumerates times of first detection.
    z = np.zeros((7, 7), complex)
    z[sender, sender] = 1
    a = np.zeros_like(z)
    powers = []
    for n in range(32):
        perm = list(range(7))
        for edge in fork["layers"][n % 4]:
            i, j = fork["edges"][edge]
            perm[i], perm[j] = j, i
        u = (1 - 1j) * np.eye(7) / 2 + (1 + 1j) * np.eye(7)[perm] / 2
        z, a = u @ z @ u.conj().T, u @ a @ u.conj().T
        a[target, target] += z[target, target]
        z[:, target], z[target, :] = 0, 0
        assert abs(np.trace(z + a) - 1) < 1e-14
        powers.append(a[sender, sender].real)
    return np.array(powers)


def test_seven_reconstructions():
    raw = reply_positions.run()
    same(raw, saved("reply_positions"))
    _, rec = meetings.read()
    fork = rec["fork"]
    answers = raw["senders"]
    common, means = [], []
    for i, (name, row) in enumerate(answers.items()):
        p, reader, times, det = reply_positions.calibration(fork, i)
        assert times[1:] == row["stops"] and len(times) == 7
        assert det != 0 and F(row["max_error_gain"]) < 15316
        assert np.array_equal(p[times] @ reader, np.eye(7))
        for target in range(7):
            if target != i:
                vals = independent(fork, i, target)
                assert abs(np.array(p[1:, target], float) - vals).max() < 1e-14
        x = np.array(row["positions"])
        v = np.array(row["per_write"])
        r = np.array(row["to_C"]["matrix"])
        b = np.array(row["to_C"]["offset"])
        assert np.linalg.matrix_rank(v, tol=1e-7) == 3
        assert abs(r @ r.T - np.eye(3)).max() < 1e-12
        assert max(row["max_location_error"], row["max_mean_error"]) < 1e-10
        common.append(2 * x @ r + b)
        means.append(2 * v @ r)
    assert abs(np.diff(common, axis=0)).max() < 1e-12
    assert abs(np.diff(means, axis=0)).max() < 1e-12
    assert answers["C"]["stops"] == [5, 6, 9, 10, 13, 14]
    assert F(answers["C"]["max_error_gain"]) == F(867, 2)


def test_first_tag_reply_is_distinct_from_light():
    r = sky_replies.run()
    same(r, saved("sky_replies"))
    assert len(r["trials"]) == 42
    e, g = [r["trials"][key] for key in ("AE", "AG")]
    assert e["arrival"] == 7 and g["arrival"] == 8
    beta = (1 + 1 / sqrt(5)) / 2
    for target, factor in ((e, 1), (g, 0.5)):
        assert target["first_reply"] == 19 and target["probability_denominator"] == 1024
        assert target["held_one_period"] == 23
        pred = 2 * sqrt(1 - beta) * acosh((1 + factor * beta) / (1 - beta))
        assert max(abs(t - pred) for t in target["surface_round_trips"]) < 1e-8
    _, rec = meetings.read()
    p = reply_positions.calibration(rec["fork"], 0)[0]
    assert np.array_equal(p[:27, 4], p[:27, 6])
    assert p[19, 4] == F(1, 1024) and p[23, 4] == F(7, 2048)
    assert p[27, 4] == F(175, 32768) and p[27, 6] == F(123, 32768)
