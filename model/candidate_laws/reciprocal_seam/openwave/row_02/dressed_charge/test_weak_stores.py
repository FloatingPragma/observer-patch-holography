"""Independently match the four words, signed field, support records and finite counts."""

import json
from math import sqrt

import numpy as np
import pytest

from . import weak_stores as s


def test_source_and_selector_record():
    data = json.loads(s.OUT.read_bytes())
    assert s.run() == data
    assert data["source"]["lead"] == 79044661257994
    assert data["source"]["manifest_sha256"] == (
        "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac")
    for bank in data["selector_counts_plus_minus"]:
        assert sum(sum(row) for row in bank["x"]) == sum(sum(row) for row in bank["y"]) == 2**22
        assert all(dark == 0 for _, dark in bank["x"])
        assert all(abs(a-b) < .006*(a+b) for a, b in bank["y"])
    assert data["confidence_99"]["width_factor"] < .00556
    assert data["confidence_99"]["rms_sum_factor"] < .00556


def test_direct_targets_for_every_selector_and_crossing():
    # Solve the final currents by the cut sums on the tree H-A-A'-H'.
    # Compare the amplitudes to the archived Collider column in its own order.
    labels, _ = s.reference()
    for arm in (0, 1):
        for mask in range(4):
            observed = s.paths(labels, arm, mask)
            for x, y, flux, coin, collar, signed in s.birth.pair.apparatus()[1]:
                key = 2*int(y == 5) + coin
                (orders, shifts, flags), amp, original, _ = observed[key]
                assert dict(orders) == labels | {s.LEFT[0]: x, s.LEFT[1]: y}
                assert shifts == (flux, 0, 0)
                assert flags == ((coin, collar), None)
                assert 2*amp == signed
                assert original == key ^ (mask if arm else 0)
    for switch in ("route", "collars"):
        zero = s.visibility(labels, "idle", **{switch: False})
        np.testing.assert_array_equal(zero, np.zeros((4, 4)))


def test_location_records_and_changed_repair_phase():
    labels, _ = s.reference()
    np.testing.assert_array_equal(s.visibility(labels, "shared"), np.ones((4, 4)))
    np.testing.assert_array_equal(s.visibility(labels, "local"), np.zeros((4, 4)))
    target = np.zeros((4, 4))
    target[:3, :3] = 1
    np.testing.assert_array_equal(s.visibility(labels, "one_term"), target)
    # Multiply every strict write with nonzero current by i, in both orientations.
    for inputs in ((6, 0), (0, 6)):
        factors = {2*int(t.flux != 0)+t.collar[0]: 1j**int(t.flux != 0)
                   for t in s.repair_terms(*inputs)}
        vector = np.array([factors[i] for i in range(4)])
        np.testing.assert_array_equal(s.visibility(labels, "phase"), np.outer(vector.conj(), vector))


def test_correlated_idle_marginal_needs_crossed_pairs():
    # Two local banks start in a Bell pair. The opened side copies its bit
    # onto the order and creates the independent coin. Neither touches its twin.
    eye = np.eye(2)
    bell = eye.ravel()/sqrt(2)
    states = []
    for arm in range(2):
        kraus = []
        for j in range(4):
            p = np.outer(eye[j//2], eye[j//2])/sqrt(2)
            kraus.append(np.kron(eye, p) if arm else np.kron(p, eye))
        np.testing.assert_allclose(sum(a.T @ a for a in kraus), np.eye(4))
        states.append(np.array([2*a @ bell for a in kraus]))
    z = states[0] @ states[1].T
    np.testing.assert_allclose(z, s.visibility(s.reference()[0], "steering"))
    np.testing.assert_allclose(np.diag(z), np.ones(4))
    moment = np.diag([0, 0, 1, 1])
    right_mean = np.trace(states[1] @ moment @ states[1].T)/4
    left_move = states[0][2] @ moment @ states[0][2]
    assert left_move-right_mean == pytest.approx(.5)
    assert s.distances(z, [.25]*4)[2] == pytest.approx(1/sqrt(2))


def test_bound_on_a_phase_sensitive_meter_and_mixed_reference():
    rng = np.random.default_rng(s.SEED)
    for _ in range(24):
        vectors = rng.normal(size=(8, 7)) + 1j*rng.normal(size=(8, 7))
        vectors /= np.linalg.norm(vectors, axis=1)[:, None]
        u, v = vectors[:4], vectors[4:]
        w = [1/2, 1/4, 1/8, 1/8]
        prior = v.T @ np.diag(w) @ v.conj()
        h = vectors.T @ vectors.conj()
        width = np.ptp(np.linalg.eigvalsh(h))
        mean = np.trace(h @ prior).real
        sigma = sqrt(np.trace(h @ h @ prior).real-mean*mean)
        z = abs(u.conj() @ v.T)
        for f, d in zip(u, s.distances(z, w), strict=True):
            obs = np.vdot(f, h @ f).real
            err = abs(obs-mean)
            assert err <= width*d
            assert err*sqrt(1-d*d) <= d*(sigma+np.linalg.norm(h @ f-obs*f))
            delta = np.outer(f, f.conj())-prior
            assert np.linalg.svd(delta, compute_uv=False).sum()/2 <= d
    assert s.distances(np.eye(4), [.25]*4)[0] == pytest.approx(sqrt(.75))
    with pytest.raises(ValueError):
        s.distances(np.eye(4), [.25]*3)


def test_zero_failure_bound_and_unequal_branch_yields():
    n = 2**20
    z = s.lower_x(n, n)
    assert ((1+z)/2)**n == pytest.approx(.01/32, rel=1e-8)
    assert 0 < s.lower_x(n-3, n) < z < 1
    assert s.lower_x(0, 0) == s.lower_x(0, 22) == 0
    with pytest.raises(ValueError):
        s.lower_x(n+1, n)
    for a, b in ((.8, .2), (.01, .5), (1., 1.)):
        f = s.hidden("partial", 0, 3)
        g = s.hidden("partial", 1, 2)
        bright = np.linalg.norm(sqrt(a)*f + sqrt(b)*g)**2/(2*(a+b))
        assert 2*bright-1 <= abs(np.vdot(f, g)) + 1e-14
