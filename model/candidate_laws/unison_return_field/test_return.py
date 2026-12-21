"""Exercise the operating laws, readers and adversarial controls on small spheres."""

import math
import numpy as np
import pytest
from ..unison import observer, versions
from ..unison_loom.circuit_work.release import compare
from . import wave, read
from .current import charge, forecast, invariance


def received(module, name, level, seed, *args):
    sample = module.trial(name, level, seed, *args)
    verify = module.trial(name, level, seed, *args, reverse=True)
    compare(sample, verify, hands=True)
    left = observer.delivered(*sample, who=0, corner_bundle=True)
    right = observer.delivered(*verify, who=20 * 4**level - 1, corner_bundle=True)
    assert left[-1]["active_sha256"] == right[-1]["active_sha256"]
    return left[:2]


def test_no_launch_and_no_network_calibration():
    for law, args in ((wave, ()), (charge, ("linked",))):
        info, tape = received(law, "spindle", 0, 61191, *args)
        assert not len(tape["lab"])
    _, tape = received(wave, "spindle", 0, 60191)
    assert read.collect(tape["lab"]) is None
    local = read.local_star(tape["lab"])
    assert local["tested"] > 0
    assert local["local"][0] > 0


@pytest.mark.parametrize("name", ["spindle", "loom"])
def test_free_recurrence_and_finite_split(name):
    _, tape = received(wave, name, 1, 63192)
    lab = tape["lab"]
    score = read.review(name, lab)
    assert score["coverage"]
    turn = versions.THETA if name == "spindle" else 0
    predicted = math.acos((3 + 2 * math.cos(turn)) / 5)
    assert read.ordered(score["local"], predicted)
    assert read.ordered(score["common"], predicted)
    assert 0 < score["worst"] < 1 and score["erased"] > 0
    assert score["fail_lattice"] == 0
    if name == "spindle":
        assert score["fail_cont"] > 0 and score["wrong"] > 0
    else:
        assert score["split"] == score["wrong"] == 0
    bad = lab.copy()
    bad[-1, 0, -3] += wave.FINE
    with pytest.raises(ArithmeticError):
        read.review(name, bad)
    bad = lab.copy()
    bad[-1, 0, -4] = bad[-2, 0, -4]
    with pytest.raises(ArithmeticError, match="clock support"):
        read.collect(bad)


def test_live_links_and_cut_current():
    for arm in charge.ARMS:
        info, tape = received(charge, "spindle", 1, 63192, arm)
        score, columns = forecast.read(info, tape, "spindle", arm)
        assert score["held"] > 0 and score["power_forecasts"] > 0
        assert score["no_turn"] == score["static"] == score["held"]
        assert score["mean_misses"] > 0 and score["excluded"] > 0
        _, lo, hi = score["current"]
        assert lo <= (arm != "mute") <= hi
        assert not lo <= (arm == "mute") <= hi
        if arm == "linked":
            ref = columns
        else:
            assert np.array_equal(ref["stock"], columns["stock"])
            assert np.max(abs(ref["charge"] - columns["charge"])) > 0.001


def test_local_frame_rotation_and_changed_incoming_phase():
    info, tape = received(charge, "loom", 1, 63192, "linked")
    lab = tape["lab"]
    near = np.array(info["neighbors"])
    base, _ = forecast.read(info, tape, "loom", "linked")
    change = invariance.align(lab, near)
    alt, _ = forecast.read(info, dict(tape, lab=change), "loom", "linked")
    assert base["no_turn"] == alt["no_turn"] == 0
    assert np.allclose(alt["current"], base["current"], atol=1e-10, rtol=0)
    assert invariance.obstruction(change, near)["spatial_floor"] > 0
    assert invariance.rigidity(change, near)["full_floor"] > 0
    change[-1, 0, -13] += wave.FINE
    with pytest.raises(ArithmeticError, match="phase orientation"):
        forecast.read(info, dict(tape, lab=change), "loom", "linked")


def test_current_variation_and_central_phase():
    invariance.check_derivative()
    rng = np.random.default_rng(42)
    a = rng.normal(size=(8, 5, 5)) + 1j * rng.normal(size=(8, 5, 5))
    u = np.linalg.qr(a[:, :3, :3])[0]
    a[:, :3, :3] = u
    before = charge.det(a)
    a[:, :3, :3] *= np.exp(0.13j / 3)
    assert np.allclose(charge.det(a), before * np.exp(0.13j), rtol=0, atol=1e-12)


def test_no_silent_mode_can_calibrate_a_frequency():
    axes = read.cosfit(np.zeros((12, 3)), 1e-6)
    assert np.array_equal(axes, np.tile([0, np.pi], (3, 1)))
    with pytest.raises(ArithmeticError, match="silent channel"):
        read.cosfit(np.array([1.0, 0.0, 1.0]), 1e-6)


def test_constant_link_rate_must_remain_eligible():
    # Detector controls only. Vary the rate from one edge to another.
    near = np.array([[j for j in range(4) if j != i] for i in range(4)])
    lab = np.zeros((10, 4, charge.WIDTH), dtype="<i4")
    t = np.arange(10)[:, None, None]
    lab[:, :, 0] = t[:, :, 0]
    phases = np.exp(0.31j * t * (near - np.arange(4)[:, None]))
    lab[:, :, -13:-10] = np.rint(wave.FINE * phases.real)
    lab[:, :, -3:] = np.rint(wave.FINE * phases.imag)
    test = invariance.rigidity(lab, near)
    assert test["excluded"] == 0
    assert test["untested"] == test["blocks"] * test["edges"]
    # One perturbed edge need not rule out a signal at the other two homes.
    # Two disjoint perturbed edges cover all homes, despite four unresolved.
    for pair in ((0, 1), (2, 3)):
        for i, j in (pair, pair[::-1]):
            k = list(near[i]).index(j)
            a = np.exp(0.13j * (j - i) * np.arange(len(lab)) ** 2)
            lab[:, i, -13 + k] = np.rint(wave.FINE * a.real)
            lab[:, i, -3 + k] = np.rint(wave.FINE * a.imag)
        test = invariance.rigidity(lab, near)
        assert test["all_edges"] == 0
        assert test["excluded"] == (0 if pair[0] == 0 else test["blocks"])


@pytest.mark.parametrize(("theta", "expected"), [(versions.THETA, 1), (0.0, 17)])
def test_stationary_matrices_by_direct_linear_solve(theta, expected):
    # Small algebra control. Use a complete graph on four sites for the
    # dimension check only. No spherical measurement is inferred from it.
    n = 4
    near = np.array([[j for j in range(n) if j != i] for i in range(n)])
    lab = np.zeros((6, n, charge.WIDTH), dtype="<i4")
    lab[:, :, 0] = np.arange(6)[:, None]
    reflection = np.kron(np.eye(n), np.full((5, 5), 0.4) - np.eye(5))
    equations = []
    for t in range(1, 6):
        shift = np.zeros((5 * n, 5 * n), complex)
        for i in range(n):
            for k, j in enumerate(near[i]):
                rev = list(near[j]).index(i)
                rank = n * min(i, j) + max(i, j)
                z = np.exp(0.13j * rank * t * np.sign(i - j))
                shift[5 * i + k, 5 * j + rev] = z
                lab[t, i, -13 + k] = round(z.real * wave.FINE)
                lab[t, i, -3 + k] = round(z.imag * wave.FINE)
            shift[5 * i + 3, 5 * i + 4] = np.exp(-1j * theta)
            shift[5 * i + 4, 5 * i + 3] = np.exp(1j * theta)
        u = shift @ reflection
        if t <= 2:
            equations.append(np.kron(u, u.conj()) - np.eye((5 * n) ** 2))
    sv = np.linalg.svd(np.vstack(equations), compute_uv=False)
    assert np.count_nonzero(sv < 1.0e-9) == expected
    assert np.min(sv[sv >= 1.0e-9]) > 1.0e-5
    assert invariance.separation(lab, near)["unresolved"] == 0
    # Frozen link comparisons must remain tied even for distinct phases.
    lab[1:, :, -20:] = lab[1:2, :, -20:]
    assert invariance.separation(lab, near)["unresolved"] == 78
