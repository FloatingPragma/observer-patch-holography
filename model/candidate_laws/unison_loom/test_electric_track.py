"""Audit hidden-address forecasts, gate marginalization and electric calibration."""

from collections import Counter, defaultdict
from itertools import product

import numpy as np
import pytest

from . import electric_track as et


def enumerate_offers(n, start, gates):
    # Every comparator, even a redundant one, gets a fresh bit. Use the actual
    # integer averaging recurrence rather than swapping occupancy bits.
    words = np.array(list(product((0, 1), repeat=len(gates))))
    stock = np.broadcast_to(start, (len(words), n)).copy()
    mask = np.zeros_like(stock, dtype=bool)
    minority = 0 if list(start).count(0) == 1 else 2
    for (a, b), word in zip(gates, words.T, strict=True):
        total = stock[:, a]+stock[:, b]
        left = (total+word)//2
        moved = left != stock[:, a]
        mask[:, a] |= moved
        mask[:, b] |= moved
        stock[:, a] = left
        stock[:, b] = total-left
    outcomes = np.zeros(n+1)
    groups = defaultdict(Counter)
    for end, fired in zip(stock, mask, strict=True):
        h = np.flatnonzero(end == minority)
        if not len(h):
            outcomes[-1] += 1
        else:
            assert len(h) == 1
            outcomes[h[0]] += 1
            groups[et.bits(fired)][et.bits(end != 1), 1 << int(h[0])] += 1
    return outcomes/len(words), groups


def test_unpruned_word_table():
    pairs = [(0, 1), (2, 3), (4, 5), (1, 2), (3, 4), (0, 5), (0, 2), (1, 4), (3, 5)]
    for order in (pairs, pairs[::-1]):
        gates = []
        for k, (a, b) in enumerate(order):
            last = sum(1 << x for x in (a, b) if not any(x in t for t in order[k+1:]))
            gates.append((1 << a, 1 << b, last))
        for start in ([2, 1, 0, 1, 0, 1], [1, 2, 1, 2, 0, 1], [0, 2, 1, 1, 0, 0]):
            marginal, groups = enumerate_offers(6, start, order)
            minority = 0 if start.count(0) == 1 else 2
            initial = et.bits(np.array(start) != 1), 1 << start.index(minority)
            np.testing.assert_array_equal(et.forecast(*initial, gates, 6), marginal)
            for mask, counts in groups.items():
                got = et.follow({initial: 1.}, gates, mask)
                assert got == {key: value/sum(counts.values()) for key, value in counts.items()}
            with pytest.raises(ValueError, match="impossible"):
                et.follow({initial: 1.}, gates, 1)


def test_separate_readers_and_latest_permitted_input():
    key = "L2-7093"
    label, launch, reports, truth, opening = et.read(key)
    assert label == 49

    def first_only():
        yield reports[0]
        raise AssertionError("read ahead to the following mask or meter")

    first = next(et.track(launch, first_only()))
    info, tape, _, *_ = et.packet(key)
    W, V, *_ = et.maxwell_sky.instrument(info)
    # Calculate the eight-mode probabilities in detector coordinates directly.
    amplitudes = tape["close"][label-2] @ W[:, :8]
    ids = list(et.sites(launch.occupied))
    predicted = []
    for i in ids:
        charges = np.zeros(len(launch.initial))
        charges[ids] = -launch.sign
        charges[i] = launch.sign
        predicted.append((charges-launch.initial) @ V)
    logp = -np.sum((predicted-amplitudes)**2, axis=1)/6
    p = np.exp(logp-logp.max())
    np.testing.assert_allclose(first["maxwell"][0][ids, 0], p/p.sum(), atol=1.e-12)
    np.testing.assert_allclose(first["firings"][0][ids, 0], .25)
    assert first["electric"][0].shape == truth[0].shape
    assert len(opening) == len(reports)


def test_electric_moments_in_seam_coordinates():
    key = "L1-6092"
    _, launch, reports, truth, opening = et.read(key)
    info, tape, *_ = et.packet(key)
    D = et.balance.design(info)[0]
    G = launch.metrics["electric"]
    W = D.T @ G
    estimates = np.stack([r["electric"][0] for r in et.track(launch, reports)])
    count = len(truth)
    observed = (tape["lo"][-count:]+tape["hi"][-count:])/2
    result = et.moments(estimates, truth, opening, G, launch.sign)
    a = (W @ et.centered(estimates)).reshape(-1, 2)
    b = (W @ et.centered(truth)).reshape(-1, 2)
    np.testing.assert_allclose(result["observation"], launch.sign*a.T@observed.ravel())
    np.testing.assert_allclose(result["cov"], 3*a.T@a)
    np.testing.assert_allclose(result["response"], a.T@b)
    np.testing.assert_allclose(result["cost"], b[:, 0]@b[:, 0]/12)
    # An arbitrary static background is unobservable. A constant candidate
    # cannot give this test a moving charge signal.
    static = np.broadcast_to(truth[0], truth.shape)
    silent = et.moments(static, truth, opening, G, launch.sign)
    assert et.combine([silent]) is None
    y = launch.sign*(truth @ np.array([.45, -.71]))+np.arange(len(G))
    calibrated = et.combine([et.moments(estimates, truth, y, G, launch.sign)])
    np.testing.assert_allclose(calibrated["gain"], [.45, -.71], atol=1.e-10)


def test_complete_histories():
    small = et.run(1)
    assert small["histories"]["L1-7092"] == {"eligible": False}
    assert abs(small["pooled"]["electric"]["gain"][0]) < .05
    data = et.run(2)
    rows = list(data["histories"].values())
    assert [r["first"] for r in rows] == [38, 49, 40, 26]
    assert [r["labels"] for r in rows] == [128, 39, 27, 19]
    assert [r["distinct"] for r in rows] == [83, 28, 23, 12]
    for name, current, ahead, top in [
        ("firings", 93, 35, 109), ("electric", 199, 48, 143),
        ("maxwell", 191, 46, 136), ("dipole", 175, 44, 129), ("fine", 196, 49, 141)
    ]:
        assert sum(r[name]["current"]["first"] for r in rows) == current
        assert sum(r[name]["next"]["first"] for r in rows) == ahead
        assert sum(r[name]["next"]["top5"] for r in rows) == top
    assert sum(r["full"]["first"] for r in rows) == 51
    assert sum(r["electric"]["current"]["unique"] for r in rows) == 92
    assert sum(r["electric"]["current"]["first"] for r in rows[1:]) == 72
    for r in rows:
        assert r["electric"]["next"]["log"] > r["firings"]["next"]["log"]
        assert r["electric"]["regret"] < r["reversed"]["regret"]
    pool = data["pooled"]
    np.testing.assert_allclose(pool["electric"]["gain"], [.918914, -.987880], atol=1.e-6)
    np.testing.assert_allclose(pool["electric"]["error"], [.142958, .069341], atol=1.e-6)
    assert abs(pool["fine"]["unit"]+pool["maxwell"]["unit"]-pool["electric"]["unit"]) < 1.e-10
    assert data["shorter"]["maxwell"]["gain"][0] > 2.5
