"""Matched sharp words, unchanged contact calibration and held terminal signs."""

import json
from pathlib import Path

import numpy as np

from . import charged_onset as c
from ...runner import check


DOC = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(c.read(), DOC)
    raw = json.loads(Path(c.m.__file__).with_suffix(".json").read_bytes())
    usual = DOC["sectors"][2]
    assert abs(usual["rate"] - raw["rate"]) < 1e-12
    np.testing.assert_allclose(
        usual["finite"], [x["observed"] for x in raw["trials"]], rtol=0, atol=4e-6
    )
    assert [round(x["first_line"], 6) for x in DOC["sectors"]] == [
        0.023415,
        0.006396,
        0.014675,
    ]


def test_stationary_histograms_and_detector():
    chart = c.d.wiring(False)
    sector, ix, fields = c.guide(chart, np.zeros(5, int))
    u = c.sweep(sector)
    port = (np.eye(90) + 1j * u) / 2
    rates = []
    odd = []
    selected = []
    for _, _, z in c.order_sectors():
        x = np.kron(np.eye(15), z)[np.argsort(ix.ravel())]
        prior = x @ x.T / x.shape[1]
        assert np.max(abs(prior.diagonal() - 1 / 90)) < 1e-14
        # Condition on the two lowers at the ends. All other stocks are positive.
        h = ix[c.d.PAIRS.index((0, 5))]
        k = sector.edges.index(c.d.BONDS[1])
        assert np.all(fields[h] == 0)
        odd.append(15 * (prior[h, h] - prior[h, sector.swaps[k, h]]).sum() / 2)
        post = port @ prior @ port.conj().T
        for rho in (prior, post):
            assert np.max(abs(u @ rho - rho @ u)) < 1e-14
        rates.append(post.trace().real)
        selected.append(post.diagonal().real[ix].sum(1))
    matrix = np.array([np.ones(3), rates, odd])
    assert np.linalg.norm(np.linalg.inv(matrix), 1) < 38
    charts = []
    for x, signs in zip(DOC["trials"], [[1, 1], [-1, 1], [-1, -1]], strict=True):
        weights = np.linalg.solve(matrix, [1, x["rate"], x["odd"]])
        assert min(weights) > 0.018 and abs(x["rate"] - 0.40757576422) < 1e-10
        charts.append(weights @ np.array(selected) / x["rate"])
        assert weights[1] * rates[1] / x["rate"] > 0.076
        for field in ("observed", "finite", "response"):
            assert min(np.array(x[field]) * signs) > 0.015
        measured = np.array(x["sums"])
        assert abs(measured).max() < 4
        result = c.m.s.weights(8 / 108) @ (
            (measured[:, 4:] - measured[:, :4]) / 2
        ).mean(0)
        assert max(abs(result - x["finite"])) < 4e-6
    # The retained port does not impose identical postselection histograms.
    assert max(abs(charts[0] - charts[-1])) > 0.005


def test_conditional_budget():
    for x in DOC["sectors"]:
        assert x["rate"] < 0.502 and max(abs(np.array(x["finite"]))) < 0.502
    assert 0.502 * (0.502 * 76 + 1) / 0.407 * 1e-5 < 0.00049
    assert 6.24 * (4530 * 1e-7 + 5e-7) + 4 * 6.31e-6 < 0.0029
