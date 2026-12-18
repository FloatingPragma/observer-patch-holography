"""Check the registered path and all questions, including failure and ambiguity."""

import json

import numpy as np
import pytest

from ...seeded_replay import check_draws
from .. import after, charge as c, meter, replay, spectrum
from . import experiment as e
from . import reader, route, sampling, transfer as t


def receipt():
    return json.loads((t.HERE / "replies.json").read_bytes())


@pytest.mark.collider
def test_live_neutral():
    assert replay.collider(neutral=True) == t.table_data()


def test_origins():
    guide = route.report()
    assert guide == receipt()["guide"]
    assert guide["paths"] == [4220, 298, 4]
    assert guide["ranks"] == [4, 4]+[3]*28
    assert guide["ties"] == [[1, 1109, 6, 8, 8], [1, 1165, 6, 8, 8],
                             [6, 1109, 3722, 3724, 3724]]
    # The local cycles have no homes in common.
    assert len(set(guide["path"])) == 18


def test_reproduction():
    recorded = receipt()
    replayed = sampling.reproduce("replies", e.report)
    # These are calculated branch probabilities, never input to a random draw.
    for a, b in zip(replayed["runs"], recorded["runs"], strict=True):
        for x, y in zip(a, b, strict=True):
            for key in ("arrival", "stops"):
                np.testing.assert_allclose(np.array(x.pop(key))/1e10, np.array(y.pop(key))/1e10,
                                           rtol=0, atol=1e-8)
    check_draws(recorded, replayed,
                "3b7d73efae3c4ab07ff501d8652255e802edc56c59869c90a7e69dffb2ac76bc")


def test_changed_draw_inputs():
    changed = sampling.Inputs("replies_rates.json")
    unit, values = changed.expected[0]
    with pytest.raises(ValueError, match="Different release probabilities"):
        changed.rates(np.array(values)/unit+1e-6, unit)
    with pytest.raises(ValueError, match="Different number"):
        changed.finish()


def test_dates():
    rows = receipt()
    # The upper and lower margins also cover simultaneous sampling error.
    results = reader.inspect(rows)
    assert results["dated"] == results["rejected"] == 28
    assert results["maximum"]+2*reader.HALF < .025
    assert results["nearest"]-2*reader.HALF > .069
    assert results["tests"] == 588
    assert results["worst"]+2*reader.HALF < .016
    assert results["wrong"]-2*reader.HALF > .038
    blank = np.zeros((12, 2))
    assert reader.choices(blank, [blank]*7)[0] == list(range(7))
    assert not reader.choices(blank, [blank+e.N]*7)[0]
    for group in rows["runs"]:
        for row in group:
            assert sorted(row["answers"]) == list(range(7))
            assert np.allclose((np.sum(row["stops"], axis=1)+row["arrival"])/1e10,
                               1, atol=1e-8, rtol=0)


@pytest.mark.parametrize("o", (0, 1))
def test_full_path(o):
    for wait in (0, t.WAIT):
        path, stopped = t.replay_path(o, wait)
        np.testing.assert_allclose(path[-1], t.exact(o, wait), atol=5e-10, rtol=0)
        np.testing.assert_allclose(-np.diff(abs(path)**2, axis=0), stopped, rtol=0, atol=1e-12)
    assert t.fidelity_bound(o) > (.921, .959)[o]
    assert min(abs(t.exact(o))**2) > (.305, .436)[o]


@pytest.mark.parametrize("o", (0, 1))
def test_independent_release(o):
    before, landed, gate, kept, p, _ = e.release(o)
    x = meter.direct(o, groups=route.GROUPS)
    assert np.linalg.norm(x-before[:, :2]*np.sqrt(kept[-1]), axis=0).max() < 2e-9
    _, u, work = c.sweep(o, groups=route.GROUPS)
    v = spectrum.calibrate(u, work)
    initial = np.column_stack([np.linalg.matrix_power(u, n) @ x for n in range(e.DATES)])
    y = initial*np.repeat(t.exact(o), 5)[:, None]
    norms = np.linalg.norm(y, axis=0)
    assert p.min() > .88 and p.max() < .93
    assert min(norms**2) > 2.6e-6
    y /= norms
    np.testing.assert_allclose(y, landed, atol=1e-6, rtol=0)
    # A missing wait leaves all neutral crossing probabilities unchanged.
    no_wait = initial*np.repeat(t.exact(o, 0), 5)[:, None]
    np.testing.assert_allclose(np.linalg.norm(no_wait, axis=0), norms, rtol=1e-13)
    pair = v.vectors[:, [0, 2]]
    assert max(np.sum(abs(pair.conj().T @ (no_wait/norms))**2, axis=0)) < .4
    power = abs(pair.conj().T @ y)**2
    leak = 1-power.sum(axis=0)
    time = sum(k for _, k, _ in meter.METERS[o])*sum(meter.ROUNDS)+e.DATES
    err = time*3e-12/6+2e-9+meter.balance_limit()
    assert max(np.sqrt(leak)+err/(norms-err)+1e-6) < .05
    for j in e.panels(o)[0]:
        elem = abs(np.vdot(pair[:, 0], e.PANEL[:, j]*pair[:, 1]))
        assert min(2*elem*np.sqrt(power[0]*power[1])/(1-leak)) > .075

    a = np.column_stack((initial/np.linalg.norm(initial, axis=0), y))
    b = np.column_stack((before, landed))
    direct = e.series(o, a, lambda z, n: np.linalg.matrix_power(u, n) @ z)
    rates = e.series(o, b, gate.advance)
    for actual, expected in zip(rates, direct, strict=True):
        np.testing.assert_allclose(actual, expected, atol=1e-6, rtol=0)
    # Cover all four local curves on both windows, separately from the point estimates.
    curves = [sig for row in receipt()["runs"][o] for site in row["signal"]["hits"]
              for sig in site]
    angle = np.angle(v.phases[0]*v.phases[2].conjugate())
    interval = after.intervals(curves, .05, reader.CURVE_HALF)
    assert (interval[:, 0] <= angle).all() and (interval[:, 1] >= angle).all()
    assert max(interval[:, 0]) > angle-.008 and min(interval[:, 1]) < angle+.008
    expected = []
    for stop in after.STOPS:
        z = np.linalg.matrix_power(u, stop) @ y[:, :2]
        block = []
        for _ in range(after.LENGTH):
            block.append((abs(z)**2).T @ e.PANEL[:, e.panels(o)[0]])
            z = u @ z
        expected.append(block)
    predicted = np.array(expected).transpose(2, 3, 0, 1).reshape(8, after.LENGTH)
    assert abs(np.array(curves)/after.CURVE_N-predicted).max() < reader.CURVE_HALF
    for signal in curves:
        freq, amp, worst = after.frequency(signal)
        assert abs(freq-angle) < 8e-5 and amp > .076 and worst < .013
