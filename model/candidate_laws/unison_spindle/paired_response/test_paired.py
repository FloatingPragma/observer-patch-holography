"""Independent checks of the local forecasts and their controls."""

from collections import Counter
import json
from pathlib import Path

import numpy as np
import pytest

from ...unison import versions, observer
from ...unison_loom import balance
from .. import clock
from ..electric_response.records import Panel
from . import boundary, challenge, native, phase, read, returns, run


def deposited(hand):
    base = Path(__file__).parent
    if hand == "loom":
        base = base.parents[1] / "unison_loom" / "paired_transport"
    records = [
        json.loads(row) for row in (base / f"{hand}.jsonl").read_text().splitlines()
    ]
    assert records[0] == dict(collider=run.PIN, services=run.SERVICE, hand=hand)
    bookings = {r["booking"]: r for r in records if "booking" in r}
    assert len(bookings) == sum("booking" in r for r in records) == 144
    return bookings


def test_native_controls_share_the_same_exposures():
    spindle, loom = deposited("spindle"), deposited("loom")
    for seed in native.SEEDS:
        key = f"L2-{seed}"
        a, b = spindle[key], loom[key]
        for name in ("home.json", "pass.npz"):
            assert a["files"][name] == b["files"][name]
        for mark in ("vacancy", "double"):
            for name in ("n", "norm", "meter", "variance"):
                assert a["result"][mark][name] == b["result"][mark][name]


@pytest.mark.parametrize("hand", run.HANDS)
def test_complete_deposit(hand):
    bookings = deposited(hand)
    for row in bookings.values():
        a, b = row["receipts"]
        assert [a["receiver"], b["receiver"]] == [
            0,
            79 if row["booking"].startswith("L1") else 319,
        ]
        assert a["active_sha256"] == b["active_sha256"]
        assert a["last_repair"] == b["last_repair"]
    original = [r for r in bookings.values() if "host_sign_differences" in r]
    assert len(original) == 16
    assert all(
        r["first_difference"] is None or r["first_difference"] > clock.STOP
        for r in original
    )
    assert (
        sum(r["host_sign_differences"] for r in original)
        == {"spindle": 353, "loom": 387}[hand]
    )
    for mark, count in (("vacancy", 1201), ("double", 781)):
        sums = Counter()
        for r in original:
            sums.update(r["result"][mark])
        assert sums["n"] == count
        _, lo, hi = returns.intervals(sums)
        assert 0 < lo < 1 < hi
        assert min(sums[k] for k in ("reverse", "omit", "other_hand")) > np.log(1000)
    matched = Counter()
    for level, seed in run.CHALLENGE:
        for arm in run.SOURCES:
            r = bookings[f"L{level}-{seed}-{hand}-{arm}"]["result"]
            if arm == "field":
                assert r["score"] > np.log(1000)
                matched.update(r["matched"])
            else:
                assert r["score"] < -np.log(1000)
    assert matched == dict(contacts=5760, direct=67, propagated=187)
    for arm in run.SOURCES:
        for mark in ("vacancy", "double"):
            trials = [
                r["result"]["returns"][mark]
                for name, r in bookings.items()
                if name.endswith("-" + arm)
            ]
            assert len(trials) == 12
            assert sum(r["paired"] - r["skip_transfer"] for r in trials) < np.log(1000)
    for level, seed in run.BOOKINGS:
        for arm in run.ARMS:
            assert f"L{level}-{seed}-{hand}-{arm}" in bookings


def test_fresh_regional_controls():
    spindle, loom = deposited("spindle"), deposited("loom")
    for arm in run.ARMS:
        rows = []
        for level, seed in run.BOUNDARY:
            a, b = (
                store[f"L{level}-{seed}-{hand}-{arm}"]
                for hand, store in (("spindle", spindle), ("loom", loom))
            )
            for name in ("home.json", "pass.npz"):
                assert a["files"][name] == b["files"][name]
            assert a["result"] == b["result"]
            rows.append(a["result"])
        for unit, width in (("home", 3), ("star", 6)):
            total = Counter()
            for row in rows:
                total.update(row[unit])
            assert total["edges"] == width * total["exposures"]
            for key in ("opening", "closing", "following"):
                log_e = boundary.log_e(total[key], total["variance"])
                response = (key == "opening" and arm == "pair") or (
                    key == "closing" and arm != "native"
                )
                if response:
                    assert log_e > np.log(1000) and total[key] > 0
                else:
                    assert log_e < np.log(1000)
        if arm == "pair":
            for mark in ("vacancy", "double"):
                assert sum(r[mark]["log_ratio"] for r in rows) > np.log(1000)


def deliveries(arm, receive=None):
    log, tape, book = run.settle(1, 231001, "spindle", arm)
    versions.audit(log, tape, book)
    first, second = [
        (
            observer.delivered(log, tape, book, who, corner_bundle=True)
            if receive is None
            else receive(log, tape, book, who)
        )
        for who in (0, 79)
    ]
    assert first[3]["active_sha256"] == second[3]["active_sha256"]
    return first[:3]


def test_balanced_assignments_excluded():
    info, _, _ = deliveries("native")
    row = read.count(info)
    table = np.array(row["table"])
    strict = row["strict"]
    assert strict > 0
    assert table[0, 1] - table[1, 0] == table[2, 1] - table[1, 2] == strict
    assert table[0, 2] == table[2, 0] == 0
    with pytest.raises(ValueError):
        read.count(dict(info, final_loads=[0, 2] + [1] * (len(info["faces"]) - 2)))


def test_boundary_response_by_explicit_appointment_sums():
    info, tape, signs = deliveries("pair")
    p = Panel(info, tape, signs)
    m = p.mesh
    result = boundary.observe(info, tape, signs, True)
    change = p.words[:, :, -1] // 3 % 3 - p.words[:, :, 0] // 27
    cumulative = change.cumsum(axis=1)
    for label in ("home", "star"):
        weights = np.zeros_like(p.flux[1:])
        known = Counter()
        for i in range(m.n):
            ids = [i] if label == "home" else [i, *info["partners"][i]]
            entry = np.isin(m.pair[:, 0], ids).astype(int) - np.isin(m.pair[:, 1], ids)
            incoming = change[ids, 1:].sum(axis=0)
            weights += incoming[:, None] * entry
            known["edges"] += int(abs(entry).sum() * len(incoming))
            for name, meter, charge in (
                ("opening", p.opening[:-1], cumulative[:, :-1] - change[:, :-1]),
                ("closing", p.close[:-1], cumulative[:, :-1]),
                ("following", p.opening[1:], cumulative[:, :-1]),
            ):
                known[name] -= incoming @ (meter @ entry - charge[ids].sum(axis=0)) / 3
        known["variance"] = np.sum(weights**2) / 3
        known["exposures"] = weights.shape[0] * m.n
        assert result[label] == pytest.approx(dict(known))


def test_gaussian_response_identity_at_one_odd_contact():
    from scipy.integrate import quad
    from scipy.special import ndtr
    from scipy.stats import norm

    def win(report):
        return ndtr(-np.tanh(report / 3 + 0.2) / np.sqrt(3))

    def average(offset):
        return quad(lambda x: norm.pdf(x, scale=np.sqrt(3)) * win(x + offset), -18, 18)[
            0
        ]

    direct = (average(1e-4) - average(-1e-4)) / 2e-4
    moment = quad(lambda x: x / 3 * norm.pdf(x, scale=np.sqrt(3)) * win(x), -18, 18)[0]
    assert direct < 0
    assert moment == pytest.approx(direct, abs=1e-9)
    assert boundary.log_e(0, 0) == 0


def test_closed_circulation_cannot_fix_the_local_gain():
    info, tape, signs = deliveries("pair")
    D = balance.design(info)[0]
    loops = balance.loops(info, D)
    home = D[0]
    four = home + D[info["partners"][0]].sum(axis=0)
    for cut in (home, four):
        np.testing.assert_array_equal(cut @ loops, 0)
        # A nonuniform response is visible. Adding a local scalar is invisible.
        gain = np.arange(len(cut))
        observed = (cut * gain) @ loops
        assert np.any(observed)
        np.testing.assert_array_equal((cut * (gain + 2)) @ loops, observed)
        assert (cut * (gain + 2)) @ cut - (cut * gain) @ cut == 2 * (cut @ cut) > 0


def test_one_turn_and_response_from_two_routes():
    info, tape, signs = deliveries("pair")
    D, _, flow, q, delta, _, opening, closing, z, B = balance.observations(
        info, tape, signs
    )
    # Divergence removes both loops, regardless of the changed controller.
    np.testing.assert_allclose(D @ B, 0, atol=1.0e-14)
    np.testing.assert_array_equal(flow @ D.T, delta)
    predicted = read.predictors(opening, closing, flow, z, B)
    # Reconstruct the binary conditional redraw with two Gaussian weights.
    v = 3 + 3 * (13 / 25) * (B**2).sum(axis=1)
    x = opening + flow - z @ B.T
    weights = [
        np.exp(-((closing - j) ** 2) / 6 - (x - j) ** 2 / (2 * v)) for j in (1, -1)
    ]
    np.testing.assert_allclose(
        (weights[0] - weights[1]) / (weights[0] + weights[1]),
        predicted["pair"],
        atol=1.0e-12,
    )
    # An equal and opposite precision-weighted change has no effect.
    changed = read.predictors(opening - v / 3, closing + 1, flow, z, B)
    np.testing.assert_allclose(predicted["pair"], changed["pair"], atol=1.0e-12)
    assert np.max(abs(predicted["single"] - changed["single"])) > 0.1
    # In a noise-free opening the projection recovers exactly the supplied gain.
    f = flow[:-1]
    result = returns.project(D, opening[1:], q[1:], f)
    assert result["norm"] > 0
    ideal = np.linalg.lstsq(D, q[1:].T, rcond=None)[0].T
    for gain in (0.0, 1.0, -1.0):
        s = returns.project(D, ideal + (gain - 1) * f, q[1:], f)
        np.testing.assert_allclose(returns.intervals(s)[0], gain, atol=1.0e-11)


def test_same_first_report_then_different_opening():
    field, meter = (Panel(*deliveries(arm)) for arm in run.SOURCES)
    expected = challenge.compare(field, meter, run.polarity(231001))
    assert expected["contacts"] == 120
    drive = field.drive()
    values = [
        challenge.identify(p.opening[1], p.close[0], drive) for p in (field, meter)
    ]
    np.testing.assert_allclose(values[0] - values[1], drive @ drive / 6, atol=1.0e-10)
    meter.tape["close"][0, 0] += 1
    with pytest.raises(AssertionError):
        challenge.compare(field, meter, 1)


def test_prediction_without_hand_outcomes():
    info, tape, signs = deliveries("pair")
    k, dst, marks, pred = phase.compare(info, tape)
    assert len(k) > 0
    assert set(marks) <= {-1, 1}
    mask = (signs != 0).astype(np.int8)
    data = clock.design(info, tape["lo"] - tape["hi"], mask)
    for i, angles in enumerate(((clock.LOW, clock.LOW * clock.RHO), (0.0, clock.LOW))):
        probability = abs(clock.amplitude(data, *angles)) ** 2
        table = np.zeros_like(signs, dtype=float)
        table[data["write"] - 1, data["receiver"]] = probability
        np.testing.assert_allclose(pred[:, 0, i], table[k, dst], atol=1.0e-7, rtol=0.0)
    with pytest.raises(ValueError):
        phase.score(pred, 0, np.zeros(len(k)))


def test_turn_order_survives_independent_frame_changes():
    rng = np.random.default_rng(4118)

    def frame():
        return np.linalg.qr(rng.normal(size=(5, 5)) + 1j * rng.normal(size=(5, 5)))[0]

    a, b, u, t = frame(), frame(), frame(), frame()
    # In the declared frames the two forward turns are the same matrix.
    go, reverse = phase.carry(t, u, u)[:2]
    moved = b @ u @ a.conj().T
    np.testing.assert_allclose(
        moved @ (a @ t @ a.conj().T), b @ go @ a.conj().T, atol=1.0e-14
    )
    np.testing.assert_allclose(
        (b @ t @ b.conj().T) @ moved, b @ reverse @ a.conj().T, atol=1.0e-14
    )
    assert np.linalg.norm(go - reverse) > 0.1
