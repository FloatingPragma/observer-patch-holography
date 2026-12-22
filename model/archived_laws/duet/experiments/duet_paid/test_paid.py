"""Check the transfer, all balances, independent amplitudes and the identification limit."""

from copy import deepcopy
import gzip
import json

import numpy as np
import pytest

from . import predict, read, release
from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.energy_clock import prepare
from model.candidate_laws.duet.quantum.instrument import Branch, event


def test_rebuild_all_forecasts_before_reading_each_capture():
    reference = json.loads((read.BASE / "results.json").read_bytes())
    assert (
        reference["sha256"]
        == "70d9cbf53fc0d700a09ee8241860d3dcb2402d2eff687b21bbaf5ad4c5a92008"
    )
    result = read.report()
    read.compare(json.loads(json.dumps(result)), reference)
    assert sum(c["new_remote"] for c in result["channels"].values()) == 19150
    for stage in (1, 2):
        assert result["gains"][stage]["coin_blind"] > 75


def test_unfunded_ordinary_contact_stays_unfunded():
    # Keep both ready and the direction fixed. Vary all attainable partner prices.
    sim = law.ExponentialRepair(np.ones(20, int), *prepare.graph())
    sim.hands[:] = np.eye(5)[4]
    adj, _ = predict.contacts()
    for i, neighbors in enumerate(adj):
        for j in map(int, neighbors):
            op = event(sim, tuple(sorted((i, j))), int(i > j), "reserve")
            for other in range(6, 9):
                for credit in (0, 1):
                    sim.reserve2.fill(6)
                    sim.reserve2[j] = other
                    sim.reserve2[i] += credit
                    sim.energy2 = sim.total()
                    row, _ = sim.compare(op, Branch((0, 0)))
                    assert row["outcome"] == (
                        "transferred" if credit else "empty_reserve"
                    )
                    assert sim.reserve2[i] == 6 and sim.reserve2[j] == other + credit
    sim.reserve2.fill(6)
    with pytest.raises(ValueError, match="No half"):
        release.emission(sim, 5, 0, np.random.default_rng(42))


def test_slot_projection_and_replay():
    rows = json.loads(gzip.decompress((read.BASE / "journals.json.gz").read_bytes()))
    for r in rows[::2048]:
        assert release.run(r[0], r[1]) == r
    for split in (0, 4, 8):
        posts = tuple((h * h + 1) % 5 for h in range(20))
        original = np.reshape(release.arrival(19, posts, split), (20, 5))
        np.testing.assert_allclose(
            original, predict.response(19, posts, split), rtol=0, atol=2e-10
        )
    r = deepcopy(rows[0])
    r[-1][1][0][5] += 1
    with pytest.raises(AssertionError):
        read.evaluate([r])


def test_alternate_payee_and_exact_source_tie():
    adj, _ = predict.contacts()
    a = [int(j in (0, 1)) for j in range(20)]
    b = [int(j in (12, 13)) for j in range(20)]
    ab = predict.choices(5, 0, b, a, None)
    ba = predict.choices(5, 0, a, b, None)
    np.testing.assert_array_equal(ab["live"], ba["live"])
    assert np.abs(ab["live"] - ab["other_edge"]).sum() > 0.01

    def branch(bit):
        cost = [0] * 20
        paid = int(adj[5, 2 * bit])
        cost[paid] += 1
        return predict.choices(0, 4, cost, a, (3, 5, paid, int(adj[5, 2 - 2 * bit])))

    left, right = branch(0), branch(1)
    np.testing.assert_array_equal(left["live"], right["opposite"])
    np.testing.assert_array_equal(right["live"], left["opposite"])
    np.testing.assert_array_equal(left["coin_blind"], right["coin_blind"])
    assert np.abs(left["live"] - right["live"]).sum() > 0.01


def test_conserved_contact_effect_and_sign_meter():
    # Check all inputs as a matrix identity, including non-launch states.
    slots, idx = predict.contacts()
    v, _ = predict.launch_and_projection(np.arange(20) % 5, 8)
    base = np.zeros((100, 20))
    for j in range(20):
        base[5 * j : 5 * j + 5, j] = v[j]
    identity = np.eye(100)
    r = 2 * base @ base.T - identity
    s = identity.reshape(20, 5, 100).copy()
    s[:, :3] = s[:, :3].reshape(60, 100)[idx]
    s[:, 4] *= -1
    s = s.reshape(100, 100)
    u = s @ r
    k = (s - r) @ (s - r) / 4
    np.testing.assert_allclose(u.T @ k @ u, k, atol=2e-14, rtol=0)
    pos, neg = (identity + r) / 2, (identity - r) / 2
    measured = pos @ (identity - s) @ pos / 2 + neg @ (identity + s) @ neg / 2
    np.testing.assert_allclose(measured, k, atol=1e-14, rtol=0)
    assert np.linalg.norm(k[:5, 5 * slots[0, 0] : 5 * slots[0, 0] + 5]) > 0.001
    for a in range(20):
        for b in range(20):
            if a != b and b not in slots[a]:
                assert not k[5 * a : 5 * a + 5, 5 * b : 5 * b + 5].any()
