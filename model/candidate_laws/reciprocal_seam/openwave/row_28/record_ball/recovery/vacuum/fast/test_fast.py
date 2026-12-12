"""Direct small circuits and independent checks at full depth."""

from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import pairwise
import json
from math import pi

import numpy as np

from . import read as r


def test_receipts():
    data = r.record()
    assert data == json.loads((r.HERE / "record.json").read_bytes())
    near, long = data["all_positive"][2:4]
    assert near["proper_ticks_if_calibrated"] > long["proper_ticks_if_calibrated"]
    assert near["paid_sixths"] < long["paid_sixths"]
    assert near["scheduled_hand"] == data["two_reversed"]["scheduled_hand"]
    assert (
        near["proper_ticks_if_calibrated"]
        / data["two_reversed"]["proper_ticks_if_calibrated"]
        > 3.99999
    )
    assert near["comparison_ticks"] - near["proper_ticks_if_calibrated"] > 6
    assert near["expected_trials_per_rejection"] > 2e57


def test_dense_returns_and_hand():
    for k in [1, 2, 3]:
        u = np.eye(3 ** (k + 1), dtype=complex)
        for i in range(k):
            move = np.kron(
                np.eye(3**i), np.kron(r.ref.exchange(pi / 3), np.eye(3 ** (k - 1 - i)))
            )
            u = move @ u
        for signs, coefficient in [([1] * 6, 4), ([1] * 4 + [-1] * 2, 1)]:
            pulse = r.parent.drive(signs)
            turn = u.conj().T @ np.kron(np.eye(3**k), pulse) @ u
            # All fresh probes start in A=0. Read every other output as a loss.
            keep = turn[:: 3**k, :: 3**k]
            leak = np.delete(turn[:, :: 3**k], np.arange(3) * 3**k, axis=0)
            np.testing.assert_allclose(
                keep.conj().T @ keep + leak.conj().T @ leak,
                r.ref.ID,
                atol=1e-13,
                rtol=0,
            )
            state = np.kron(r.ref.ID, np.kron(keep, keep)) @ r.ref.prepare().ravel()
            rho = r.ref.home(state)
            u_active = 1 - Q(r.scale(k, coefficient)["loss"])
            np.testing.assert_allclose(
                3 * rho,
                np.diag([float(u_active), float(u_active), 1]),
                atol=1e-13,
                rtol=0,
            )
            rates = r.ref.read_home(rho)
            assert rates["H"]["to_reference"] == r.ball.rounded(
                16 * float(u_active) / 75
            )
            assert rates["H"]["from_reference"] == r.ball.rounded(16 / 75)
            g = r.parent.decode(state.reshape(3, 3, 3))
            assert (
                abs(
                    r.ball.calibrated(g / np.sqrt(float(u_active)), r.parent.rec.REF)
                    - 1
                )
                < 1e-12
            )


def test_small_intervals_keep_relative_precision():
    for k in (96, 98, 100):
        ray = r.backward(k)
        np.testing.assert_allclose(
            abs(ray[1:]) ** 2,
            [0.75 * 4.0 ** (j - k) for j in range(1, k + 1)],
            rtol=1e-12,
            atol=0,
        )
        with localcontext() as context:
            context.prec = 140
            p = Decimal(4) ** (-k)
            ds = -(1 - 2 * p).ln() * 2
            assert abs(r.scale(k)["log_interval"] / float(ds) - 1) < 1e-14


def test_cut_by_subtree_sums():
    report = r.record()
    src = r.ball.path(None)
    extension = report["aperture"]
    spine = extension["chain"]
    assert len(set(spine)) == len(spine) == 101
    leaves = dict.fromkeys(spine, 0)
    for a, b in extension["negative_leaves"]:
        assert a in spine and b not in spine
        leaves[a] += 1
    load = 0
    extra = 9 * sum(leaves.values())
    for a, b in reversed(list(pairwise(spine[1:]))):
        load += 1 - 3 * leaves[b]
        assert abs(load) <= 3
        extra += load**2
    assert load == 0
    assert Q(extension["parked_cost"]) == Q(
        extra + sum(f * f for _, _, f in src["fields"]), 36
    )
