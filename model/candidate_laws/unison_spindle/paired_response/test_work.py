"""Tests for noisy allocation, independently reversed and scored."""

from collections import Counter
import json
from itertools import product
from math import exp, sqrt
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import ndtr

from ...chime import sphere
from ...unison import observer
from ...unison_loom import balance
from ..electric_response.records import Panel
from . import accounts, run, work, work_read, work_packets
from .test_paired import deliveries, deposited


def gaussian_rate(u, penalty=0.5):
    """Integrate over the observed report, including both sides of saturation."""

    def weighted(y):
        return exp(-max(0, y + penalty) / 3 - (y - u) ** 2 / 6) / sqrt(6 * np.pi) / 2

    return sum(
        quad(weighted, a, b, epsabs=1e-14)[0]
        for a, b in ((-np.inf, -penalty), (-penalty, np.inf))
    )


@pytest.mark.parametrize("u", [-8.0, -2.0, -0.5, 0.0, 0.5, 2.0, 8.0])
def test_local_balance_and_derivative(u):
    rate = gaussian_rate(u)
    active = exp(-u / 3) * ndtr((u - 0.5) / sqrt(3)) / 2
    assert rate == pytest.approx(active + ndtr((-u - 0.5) / sqrt(3)) / 2, abs=1.0e-12)
    assert rate == pytest.approx(exp(-u / 3) * gaussian_rate(-u), abs=1e-12)
    step = 1e-4
    derivative = (gaussian_rate(u + step) - gaussian_rate(u - step)) / (2 * step)
    assert -derivative == pytest.approx(active / 3, abs=1.0e-10)
    if u:
        assert abs(gaussian_rate(u, 0) - exp(-u / 3) * gaussian_rate(-u, 0)) > 1.0e-4


def test_local_relabelling_and_order():
    # Three contacts per home, with both orientations and strict repairs.
    pairs = [(0, 1), (2, 3), (1, 2), (0, 3), (0, 2), (1, 3)]
    peers = [[1, 3, 2], [0, 2, 3], [3, 1, 0], [2, 0, 1]]
    layers = [sphere._layers(pairs, peers, reverse=x) for x in (False, True)]
    rng = np.random.default_rng(763)
    for start in product(range(3), repeat=4):
        lo, hi = rng.normal(size=(2, len(pairs))) * 3
        runs = []
        for i, implementation in enumerate((work.advance, work.replay)):
            loads = np.asarray(start, dtype=np.uint8)
            check = loads.copy()
            coins = implementation(check, layers, lo, hi)
            words = sphere._pass(loads, layers[1 - i], coins)
            np.testing.assert_array_equal(loads, check)
            runs.append(words)
        np.testing.assert_array_equal(*runs)
    # Reverse endpoint names. The oriented mean changes sign as well as Z.
    for a, b in ((0, 1), (1, 2), (1, 0), (2, 1)):
        layer = [[np.array([[0], [0], [1], [0], [0]])]] * 2
        for sign in (-1, 1):
            o = np.array([0.7])
            z = np.array([sign * 2.0])
            coin = work.advance(np.array([a, b]), layer, o + z, o - z)
            reverse = work.advance(np.array([b, a]), layer, -o - z, -o + z)
            assert coin[0] + reverse[0] == 1


def test_work_packets_and_matched_prediction():
    quiet, positive, negative = (
        work.WorkPanel(*deliveries(arm, work_packets.delivered)) for arm in work.PULSES
    )
    for p, direction in ((positive, 1), (negative, -1)):
        assert work_read.pulse(quiet, p, direction)["contacts"] == 120
    with pytest.raises(ValueError, match="incompatible contact records"):
        Panel(quiet.info, quiet.tape, quiet.signs)
    # A projected unit for each transfer recovers the source noiselessly.
    p = quiet
    *_, B = balance.observations(p.info, p.tape, p.signs)
    g = p.flux * p.odd
    force = np.linspace(-2.0, 2.0, p.flux.size).reshape(p.flux.shape)
    close = np.cumsum(p.flux - force, axis=0)
    stats = work_read.source(g, close, force, B)
    assert stats["signal"] == pytest.approx(np.sum(g**2))
    t = len(close)
    diff = np.eye(t) - np.eye(t, k=-1)
    exact = 3 * np.sum((diff.T @ g) ** 2) + 39 / 25 * np.trace((g @ B) @ (g @ B).T)
    assert stats["noise"] == pytest.approx(exact)


def test_packet_changes_rejected():
    log, tape, book = run.settle(1, 231001, "spindle", "work")
    items = list(observer.packets(log, tape, book))
    with pytest.raises(ValueError, match="split disagrees"):
        observer.unpack(items, corner_bundle=True)
    work_packets.unpack(items[::-1])
    with pytest.raises(ValueError, match="origin"):
        work_packets.unpack(items[:-1])
    broken = items[0]["close"].copy()
    broken[0, 0] += 1
    with pytest.raises(ValueError, match="Conflicting"):
        work_packets.unpack([dict(items[0], close=broken), *items[1:]])
    root = items[-1]["root"].copy()
    root[0] ^= 1
    with pytest.raises(ValueError, match="active record"):
        work_packets.unpack([*items[:-1], dict(items[-1], root=root)])


def test_deposited_work():
    deposits = {hand: deposited(hand) for hand in run.HANDS}
    signs = {}
    effects = {key: Counter() for key in ("vacancy", "double")}
    changes = {key: Counter() for key in ("positive", "negative")}
    for level, seed, arm in run.cases("work"):
        matched = []
        for hand, deposit in deposits.items():
            row = deposit[f"L{level}-{seed}-{hand}-{arm}"]
            values = row["result"]
            matched.append(
                (
                    row["files"]["home.json"],
                    row["files"]["pass.npz"],
                    {k: v for k, v in values.items() if "_" not in k},
                )
            )
            if arm == "work":
                for tag in effects:
                    signs.setdefault((hand, tag), Counter()).update(
                        values[f"{hand}_{tag}"]
                    )
        assert matched[0] == matched[1]
        if arm == "work":
            for tag, total in effects.items():
                total.update(values[tag])
        else:
            changes[arm].update(values)
    assert sum(r["n"] for r in effects.values()) == 54165
    for total in effects.values():
        s = work_read.estimate(total)
        assert 0 < s["gain"][1] < 1 < s["gain"][2]
        assert 0 < s["slope"][1] < s["moment"] < s["slope"][2]
        assert min(s[k] for k in ("independence", "fair", "naive", "reverse")) > np.log(
            1000
        )
    for v in signs.values():
        assert min(v[k] for k in ("reverse", "omit", "other_hand")) > np.log(1000)
    assert changes["positive"] == dict(contacts=5760, direct=97, propagated=249)
    assert changes["negative"] == dict(contacts=5760, direct=74, propagated=206)


def test_cost_against_kinetic_differences():
    p = work.WorkPanel(*deliveries("positive", work_packets.delivered))
    *_, z, B = balance.observations(p.info, p.tape, p.signs)
    # Construct exact meters on this path and verify both directions.
    force = z @ B.T
    before = np.sin(p.opening)
    after = before + p.flux
    delta = ((after**2 - before**2) / 12).sum(axis=1)
    np.testing.assert_allclose(accounts.amounts(p.flux, before), delta, atol=1.0e-12)
    recovered, variance = accounts.after(p.flux, after - force, z, B)
    np.testing.assert_allclose(recovered, delta, atol=1.0e-12)
    covariance = np.eye(len(B)) + (13 / 25) * (B @ B.T)
    np.testing.assert_allclose(
        variance, np.sum((p.flux @ covariance) * p.flux, axis=1) / 12, atol=1.0e-12
    )
    summary = accounts.summarize_panel(p)
    loss = np.any((p.flux[2:] != 0) & ~p.odd[2:], axis=1)
    for label, group in (("continuing", ~loss), ("ending", loss)):
        weights = np.zeros_like(p.close)
        weights[1:-1] += p.flux[2:] * group[:, None]
        weights[2:] += p.flux[2:] * group[:, None]
        mid = summary["mid_" + label]
        assert mid["variance"] == pytest.approx(np.sum(weights**2) / 48)
        assert mid["work"] == pytest.approx(np.sum(weights * p.close) / 12, abs=1.0e-12)


def test_work_payments():
    rows = json.loads(Path(__file__).with_name("accounts.json").read_bytes())
    assert set(rows) == {
        f"L2-{301002+1000*k}-" + ("negative" if k % 2 else "positive")
        for k in range(12)
    }
    result = accounts.estimate(rows)
    assert result["continuing"]["writes"] == 1300
    assert result["ending"]["pairs"] == 254
    for key in ("continuing", "post_continuing", "mid_continuing"):
        assert result[key]["pairs"] == 0 and result[key]["lower"] > 0
    for key in ("ending", "post_ending"):
        row = result[key]
        assert row["lower"] < 0 < row["upper"]
        assert row["df"] == 165 and 0 < row["p"] < 0.001
    assert result["mid_ending"]["lower"] > 0
    for key in ("vacancy", "double"):
        mark = result[key]
        assert mark["opening"] < 0 < mark["previous"]
        assert mark["opening"] + mark["hits"] / 6 > 0
