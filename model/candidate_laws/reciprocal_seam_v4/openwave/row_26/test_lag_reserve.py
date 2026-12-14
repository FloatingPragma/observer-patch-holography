"""Compare the binary certificate with the complete stationary colour registers."""

import json

import numpy as np

from . import lag_reserve as a
from .history_check import compare

REC = json.loads(a.OUT.read_bytes())


def test_replay_and_cardinality():
    compare(a.read(), REC, ("rival", "reference", "extra_nats", "modular_score"))
    assert [row["rank"] for row in REC["through_lag"]] == [4, 7, 8, 10]
    assert [row["trials"] for row in REC["extra_settings"]] == [12, 66]
    for entry in REC["through_lag"][:3] + REC["extra_settings"]:
        assert entry["extra_nats"] > 5 * REC["allowance"]
    assert REC["through_lag"][3]["extra_nats"] == 0
    assert REC["physical_slack"] is None


def test_mixture_witnesses_and_dual():
    p, d, R = a.lines()
    for n, result in enumerate(REC["through_lag"] + REC["extra_settings"]):
        extra = (
            list(map(tuple, result["best"]))
            if n >= 4
            else [s for s in a.SETTINGS if s[1] <= n]
        )
        B = R[:, a.cols(extra)]
        q = np.array(result["rival"]) / a.UNIT
        assert min(q) > 0.001 and abs(q.sum() - 1) < 1e-9
        assert max(abs((q - p) @ B)) < 1e-9

        def h(r):
            return -r @ np.log(r / d)

        assert abs(h(q) - h(p) - result["extra_nats"] / a.UNIT) < 1e-8
        # At a positive maximum the entropy gradient belongs to the meter span.
        grad = np.log(q / d)
        fit = np.linalg.lstsq(B, grad, rcond=1e-8)[0]
        assert max(abs(B @ fit - grad)) < 1e-7
    c = np.array(REC["modular_score"]) / a.UNIT
    assert max(abs(R[:, a.cols(a.TRIPLE)] @ c + np.log(p / d))) < 1e-8
    assert 2e-6 * sum(abs(c[1:])) + 2e-8 < 0.000115 < REC["allowance"] / a.UNIT


def test_direct_three_colour_check():
    b = a.reserve.sig
    bank, d = b.lines()
    r, gates = b.sr.inputs()
    probabilities = b.weights(r["reference"])
    p, ranks, R = a.lines()
    order = np.argsort(probabilities)
    ids = np.argsort(p)
    np.testing.assert_allclose(probabilities[order], p[ids], atol=1e-11, rtol=0)
    assert np.array_equal(ranks[ids], d[order])
    for i, j in zip(order, ids, strict=True):
        np.testing.assert_allclose(a.row(bank[i]), R[j], rtol=0, atol=2e-10)
        later = gates[0] @ bank[i] @ gates[0].conj().T
        reverse = np.arange(243).reshape((3,) * 5).transpose().ravel()
        np.testing.assert_allclose(
            later[np.ix_(reverse, reverse)], bank[i], rtol=0, atol=1e-11
        )
    full = b.matrix(False, b.RESET)[order]
    early = R[ids][:, a.cols([s for s in a.SETTINGS if s[1] <= 2])]
    assert np.linalg.matrix_rank(full, tol=1e-8) == 8
    assert np.linalg.matrix_rank(np.column_stack([early, full]), tol=1e-8) == 8
