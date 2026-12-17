"""Read the same terminal reports and check the intermediate instruments."""

import numpy as np
import pytest
from scipy.linalg import expm

from . import reach_clock as r


def test_replay():
    raw = r.track.load("reach_clock")
    fresh = r.check()
    assert raw["trial_digest"] == fresh["trial_digest"]
    assert raw["source"] == fresh["source"]
    for name, floor in (
        ("first_pair_rejections", 110),
        ("other_three_rejections", 337),
    ):
        counts = raw[name]
        assert counts == fresh[name]
        assert sum(v > 0 for v in counts.values()) == 48
        assert min(v for v in counts.values() if v) == floor
    assert len(fresh["cuts"]) == 16 and len(fresh["ranks"]) == 3
    for key, front in fresh["cuts"].items():
        np.testing.assert_allclose(
            raw["cuts"][key]["held"], front["forecast"], atol=1e-10, rtol=0
        )
        if "1" in key and "0" in key:
            assert front["crossing_witness"] > 0.12499
    for probe in fresh["pulses"]["pulses"]:
        estimate = np.array(probe["endpoint_prediction"])
        assert np.max(abs(estimate - probe["moved_to_end"])) > 0.027
        assert np.max(abs(estimate - fresh["pulses"]["no_pulse"])) > 0.016
    assert fresh["regroup"]["from_7_to_12"] < 1e-20


def test_inference_without_a_turn_table():
    source, edges, plan, _ = r.panels()
    logs = r.track.load("pace_logs")
    words, _ = r.track.decode(
        logs["teams"][0],
        r.track.load("dial_clock")["reports"],
        source["holders"],
        logs["launch"],
    )
    # Order of input rows cannot affect the answer.
    assert r.learn(edges, words[::-1, :2]) == plan
    with pytest.raises(ValueError, match="passage"):
        r.learn(edges, np.vstack([words[:, :2], [0, 2]]))
    with pytest.raises(ValueError, match="passage"):
        r.learn(edges, np.zeros((12, 2), dtype=int))


def test_all_insertions():
    """Every old and new endpoint block, including all neutral columns."""
    source, edges, plan, _ = r.panels()
    names = source["holders"]
    _, s, _, labels = r.c.w.apparatus()
    order = [
        next(i for i, e in enumerate(s.edges) if set(e) == {names[a], names[b]})
        for a, b in edges
    ]
    flux = np.asarray(s.fluxes)
    bits = flux[:, order] != 0
    loc = labels == 1
    U = r.c.w.calibrated_period()
    identity = np.eye(len(U))
    blocks = []
    for j, e in enumerate(order):
        layer = next(i for i, g in enumerate(s.layers) if e in g)
        price = flux[:, e] ** 2 / 108
        exchange = np.pi / 4 * (identity - identity[s.swaps[e]])
        active = expm(-1j * (np.diag(price) + exchange))
        blocks.append(
            np.exp(-1j * (2 - layer) * price[:, None])
            * active
            * np.exp(-1j * layer * price)
        )
        for other in range(6):
            if j != other:
                assert np.array_equal(bits[s.swaps[e], other], bits[:, other])
    for mask in plan["valid"]:
        first, last = identity, identity
        for j in np.argsort(plan["schedules"][0]):
            if mask[j]:
                first = blocks[j] @ first
            else:
                last = blocks[j] @ last
        assert np.max(abs(last @ first - U)) < 1e-12
        mixed = np.where(mask, bits[:, None, :], bits[None, :, :])
        for h in range(7):
            select = loc[:, h]
            target = (mixed == bits[select][0]).all(axis=2)
            through = last[:, select] @ first[select, :]
            assert np.max(abs(through - U * target)) < 1e-12


def test_rejected_and_admissible_operator_sets():
    _, edges, plan, _ = r.panels()
    Q = r.track.signature(range(7), edges, 6)
    U = r.c.w.calibrated_period()
    fibre = (r.c.w.apparatus()[3] == 1) / np.sqrt(20)
    u = fibre.T @ U @ fibre
    before = np.stack([np.diag(bit) for bit in Q.T])
    after = u.conj().T @ before @ u
    for mask in r.MASKS:
        read = np.where(np.array(mask)[:, None, None], after, before)
        size = np.linalg.norm(read[:, None] @ read - read @ read[:, None])
        if mask in plan["valid"]:
            assert size < 1e-11
        else:
            assert size > 0.6
    for a, b, _, h, *_ in plan["direct"]:
        A = np.diag((Q[:, a] != Q[h, a]).astype(float))
        B = np.diag((Q[:, b] != Q[h, b]).astype(float))
        assert np.linalg.norm(A @ B) == 0
        assert np.linalg.norm(A @ u.conj().T @ B @ u, 2) > 0.3534
