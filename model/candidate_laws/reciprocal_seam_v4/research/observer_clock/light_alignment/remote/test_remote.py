"""Check the remote instrument against independent field, charge and clock controls."""

from itertools import product

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.sparse.linalg import splu

from ..joint_price import bath, ground, supplier
from ..pair_source import loops, pulse
from . import detector, moments, payment, readout, slope


@pytest.fixture(scope="module")
def result():
    return readout.compare()


def test_refund_and_debit_against_independent_gradient_projection(result):
    chart, d, _ = loops.geometry()
    factor = splu((d.T @ d).astype(float).tocsc())
    calibration = result["payment"]
    assert calibration["miss_ceiling"] < 6e-11
    for book, reader in zip(calibration["probes"], result["receivers"], strict=True):
        i = book["index"]
        probe = np.zeros(len(chart.seams))
        probe[i] = bath.J
        fixed = d @ factor.solve(d.T @ probe)
        y = []
        for (u, v), window, pair in zip(payment.BITS, book["volts"], book["intervals"], strict=True):
            wire = loops.route(chart, bath.source.positions(None, -bath.J, u, v))
            mean = d @ factor.solve(d.T @ wire)
            y.append(mean[i])
            assert window[0] <= mean[i] <= window[1]
            for sign, row in zip((-1, 1), pair, strict=True):
                shifted = mean+sign*fixed
                delta = bath.CHI*(shifted @ shifted-mean @ mean)
                assert row["price"][0] <= delta <= row["price"][1]
                bucket = row["first_step"]*supplier.UNIT
                kept, gate = supplier.switch([1.], [delta], bucket)
                assert list(kept) == [0] and abs(gate[1, 0]) == 1.
        assert reader["error"] < 7e-13
        assert reader["terminal_heat"] < 3e-42
        for limits in [y, *np.asarray(book["volts"]).T]:
            channel = detector.transfer(reader, limits)
            assert max(1-channel.diagonal()) <= reader["error"]
            np.testing.assert_allclose(channel.sum(axis=1), 1., atol=2e-15, rtol=0)
        damaged = np.asarray(book["volts"])
        damaged[0] = damaged[1]
        with pytest.raises(ValueError):
            detector.settings(damaged)
    refund = calibration["probes"][2]["intervals"][0][0]
    assert refund["first_step"] == 0 and refund["price"][1] < -.001


def test_a_bridge_hides_another_charged_pair():
    chart, d, _ = loops.geometry()
    curl, _ = pulse.faces(chart)
    outside = {i for link in (*payment.LINKS, *bath.LINKS) for i in link}
    for k in np.flatnonzero(curl.getnnz(axis=1) == 0):
        if outside.isdisjoint(chart.seams[k]):
            break
    else:
        raise AssertionError("Missing test bridge")
    extra = np.zeros(len(chart.seams))
    extra[k] = bath.J
    gradient = d @ splu((d.T @ d).astype(float).tocsc()).solve(d.T @ extra)
    np.testing.assert_allclose(gradient, extra, atol=1e-12)
    assert np.count_nonzero(d.T @ extra) >= 1
    for link in payment.LINKS:
        assert abs(gradient[chart.index[link]]) < 1e-13
    assert abs(bath.CHI*(gradient @ gradient)-1/12) < 1e-13


def test_independent_oscillator_probe_including_the_commutator_phase():
    theta, strength, offset = .72, .81, .4
    a = np.diag(np.sqrt(np.arange(1, 22)), 1)
    weights = np.convolve(np.ones(7)/7, np.ones(7)/7)
    rays = []
    for sign in (-1, 1):
        ray = np.eye(len(a), dtype=complex)[:, 0]
        for j, w in enumerate(weights):
            q = a*np.exp(-1j*theta*j)
            generator = q+q.conj().T+offset*np.eye(len(a))
            ray = expm(-1j*sign*strength*w*generator) @ ray
        rays.append(ray)
    tail = strength*detector.pulse(theta, width=7, draws=2)
    assert abs(np.linalg.norm(a @ rays[0])-abs(tail)) < 1e-13
    expected = np.exp(-2j*strength*offset-2*abs(tail)**2)
    assert abs(np.vdot(*rays)-expected) < 1e-13
    assert abs(expected) < .999
    frequencies = np.linspace(.05, 1.24, 517)
    assert abs(detector.pulse(frequencies)).max() <= (40/detector.WIDTH)**detector.DRAWS


def test_both_remote_receivers_and_the_held_probe(result):
    for i, outcome in enumerate(result["trials"]):
        shared, split = outcome["common"], outcome["split"]
        assert shared["connected"][1] < 0 and split["connected"][1] < 0
        for branch in [shared, split]:
            assert branch["activation"]["success_floor"] > .975
            assert branch["stopping_work"][1] < 0
            assert np.all(np.asarray(branch["widths"]) < branch["coarse"])
            for report in branch["reports"]:
                assert sum(report["counts"]) == branch["size"]
                assert report["connected"][1] < 0
                assert 0 < report["field"][0] < report["field"][1] < .01
                for field in ("static", "connected", "field"):
                    assert report[field][0] <= branch[field][1]
                    assert branch[field][0] <= report[field][1]
        for a, b in zip(shared["reports"], split["reports"], strict=True):
            low, high = (b, a) if i == 0 else (a, b)
            assert low["connected"][1] < high["connected"][0]
        for trial in outcome["weak"]:
            a, b, reserved = trial["reports"]
            for row in (a, b, reserved):
                minus, plus = row["law"]
                lo, hi = row["observed"]
                assert lo > 0 and lo < minus[0]-plus[1] < minus[1]-plus[0] < hi
            for source in (a, b):
                assert source["third"][0] < reserved["observed"][1]
                assert reserved["observed"][0] < source["third"][1]
    normal = result["trials"][0]
    assert normal["common"]["static"][0] > normal["split"]["static"][1]
    assert normal["common"]["other"][1] < normal["split"]["other"][0]


def test_coefficient_on_small_explicit_product_oscillators():
    # Build the generator without a projected direction, cap on total number
    # or sparse force blocks. Two quanta on each axis suffice at second order.
    eye = np.eye(3)
    lower = np.diag([1., np.sqrt(2.)], 1)
    creators = [np.kron(lower.T, eye), np.kron(eye, lower.T)]
    eye = np.eye(9)
    positions = np.array(list(product((0, 1), repeat=2)))
    theta = np.array([.31, .75])
    signal = np.array([.12, -.17])
    direct = bath.Field(theta, np.array([[0., .12, .17], [0., -.17, 0.]]),
                        np.zeros((1, 3)), np.empty((0, 3)))

    def covariance(t, rate, common):
        h = sum(np.eye(4)-np.eye(4)[np.arange(4)^k] for k in (1, 2))
        h = np.kron(rate*h, eye)
        for i, (x, y) in enumerate(positions-.5):
            arm = slice(9*i, 9*i+9)
            shift = signal*x+np.array([.17, 0.])*y if common else signal*x
            for op, w, offset in zip(creators, theta, shift, strict=True):
                field = op+t*offset*eye
                h[arm, arm] += w*(field @ field.T)
            # Static interaction is present on both versions.
            h[arm, arm] += t*t*.003*x*y*eye
        v = np.linalg.eigh(h)[1][:, 0].reshape(4, -1)
        p = np.sum(v**2, axis=1)
        return p[0]*p[3]-p[1]*p[2]

    for rate in slope.RATES:
        t = .001
        # The omitted independent right oscillator contributes only a
        # one-position correction, which cancels at this order.
        answer = (covariance(t, rate, True)-covariance(t, rate, False))/t**2
        assert abs(slope.coefficient(direct, rate)-answer) < 1e-9


def test_the_held_rate_and_two_original_controls(result):
    assert [r["rate"] for r in result["slopes"]] == list(slope.RATES)
    for i, row in enumerate(result["slopes"]):
        actual = np.asarray(row["observed"])
        expected = row["modes"]
        assert min(actual*expected) > 0
        assert not actual[0] <= expected <= actual[1]
        assert max(abs(actual-expected)) < 8e-7
        assert abs(row["window"]["estimate"]-expected) < row["window"]["bias"] < 2e-7
        assert row["window"]["gain"] < .034
        if i == 2:
            assert 1.12e-5 < actual[0] < actual[1] < 1.13e-5 < expected
