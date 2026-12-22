from copy import deepcopy

import numpy as np
import pytest
from scipy.stats import binom

from . import read, run


def model_return(edges, stops):
    """Check all return probabilities using the even sector of exchange."""
    graph = np.array(run.run.layout()[0])
    p = np.full(20, np.exp((np.sqrt(5) - 3) / 32))
    for a, b in edges:
        p[[a, b]] *= np.exp(-1 / 64)
    w = 2 * len(edges)
    contacts = p[:, None] / (3 * (1 / p[:, None] + 1 / p[graph]))
    odd = (p * w / 128) ** 2
    even = 1 - contacts.sum(axis=1) - odd
    proj = (np.sqrt(contacts / 6).sum(axis=1) + np.sqrt(even / 2)) / np.sqrt(20)
    d = np.diag(even - odd)
    for i, adj in enumerate(graph):
        for s, j in enumerate(adj):
            d[i, j] = np.sqrt(contacts[i, s] * contacts[j, list(graph[j]).index(i)])
    vals, vectors = np.linalg.eigh(d)
    if not edges:
        vals[-1] = 1.0
    weights = 2 * (proj @ vectors) ** 2 / (1 + vals)
    n = np.asarray(stops)
    amp = (
        np.cos(np.outer(n, np.arccos(vals))) @ weights
        + (1 - weights.sum()) * (-1.0) ** n
    )
    return np.clip(amp**2, 0, 1)


def test_return_without_funding_labels():
    rows = read.records()
    bounds = read.forecast(rows)
    assert max(bounds[:, 1] - bounds[:, 0]) < 0.32
    assert sorted(read.audit(rows, bounds)) == list(range(0, 21, 2))
    receiver = [{"books": [{"slots": b["slots"]} for b in a["books"]]} for a in rows]
    np.testing.assert_array_equal(read.forecast(receiver), bounds)
    altered = deepcopy(rows)
    offers = next(b["redemption"][1] for b in altered[0]["books"] if "redemption" in b)
    offers.pop(0)
    with pytest.raises(ValueError):
        read.audit(altered, bounds)


def test_actual_ledger_and_each_sign_fraction():
    for row in read.records():
        edges = [(a, b) for _, a, b, *_ in row["bills"]["strict"]]
        assert len(set(i for pair in edges for i in pair)) == 2 * len(edges)
        assert len(row["bills"]["payments"]) == 19
        funds = np.zeros(20, int)
        for a, b in edges:
            funds[[a, b]] += 1
        for a, b, offers in row["bills"]["payments"]:
            n = read.transfers(offers)
            assert funds[a] == n
            funds[a] -= n
            funds[b] += n
        assert funds[5] == read.transfers(row["bills"]["measured"])
        assert len(row["digests"]) == len(run.STOPS)
        totals = np.array([b["slots"] for b in row["books"]])
        assert (totals.sum(axis=(0, 2)) == run.SHOTS).all()
        counts = totals[5, :, 3]
        probs = model_return(edges, run.STOPS)
        assert np.min(binom.cdf(counts, run.SHOTS, probs)) >= 0.01 / 2000
        assert np.min(binom.sf(counts - 1, run.SHOTS, probs)) >= 0.01 / 2000


def test_apparatus_and_charge_reversal():
    x = np.zeros((20, 5), complex)
    x[5, 3] = 1
    original = x.copy()
    run.apparatus(x)
    assert np.max(abs(x - run.G / np.sqrt(20))) < 1e-14
    run.apparatus(x, inverse=True)
    np.testing.assert_allclose(x, original, atol=1e-14, rtol=0)
    rng = np.random.default_rng(42)
    edges = list(run.matching(rng))[:6]
    a, _ = run.opening(edges, rng)
    b, _ = run.opening([(j, i) for i, j in edges], rng)
    assert np.array_equal(a.electric, -b.electric) and np.count_nonzero(a.electric) == 6
    assert np.array_equal(a.directions(), b.directions())
    stops = [0, 1, 7, 23, 125]
    direct = run.probabilities(a, stops)
    np.testing.assert_allclose(
        [direct[n][28] for n in stops], model_return(edges, stops), atol=5e-13, rtol=0
    )
