"""Check resolved and unresolved frequency windows and full spin transport."""

import numpy as np
import pytest
from scipy.sparse.linalg import expm_multiply

from .....reciprocal_seam_v6.geometry import load_sphere
from ....reader import Band
from ...law import hopping
from ..contact import panel
from .calibration import SHIFTS, comparison, infer, pilot
from .experiment import calculate
from .law import Repair
from .multiplet import launch, reduced, spin_launches
from .path import HOMES, wiring
from .spectrum import COUNT, STRIDE, Returns, majority, read, spectroscopy
from .spin import EARLY, LATE, WINDOW, appointment, at_duration, bottom, clock, recovery
from .witness import bases, predict


def test_finite_spectrum_reader():
    tick = Band(.001, .001)
    angle = -19.712*tick.low*STRIDE
    p = np.exp(-1j*angle*np.arange(COUNT))
    spectrum = majority(Returns((), p), tick)
    assert spectrum["weight_at_least"] > .98
    assert spectrum["frequency"].low < -19.712 < spectrum["frequency"].high
    assert majority(Returns((), np.eye(1, COUNT)[0]), tick) is None
    with pytest.raises(ValueError):
        majority(Returns((), p), Band(.001, .002))
    with pytest.raises(ValueError):
        majority(Returns((), p[:-1]), tick)
    with pytest.raises(ValueError):
        read(Returns((), p), tick)


def test_return_train_against_independent_orbit_evolution():
    result = spectroscopy(calculate())
    mean = result["paired_mean"]
    line = result["paired_majority_intervals"]
    assert 11.998 < mean.low < 12 < mean.high < 12.002
    assert 12.174 < line.low < line.high < 12.192
    gate = result["launches"][0]["duration"]
    assert WINDOW.low <= gate.low <= gate.high <= WINDOW.high
    e, v = np.linalg.eigh(reduced(wiring(), Repair()).toarray())
    for arm, c, w in zip(result["launches"], (-1, -1, 1, 1), (-1, 1, -1, 1), strict=True):
        a = launch(1, 0, c, w) @ v
        b = launch(1, 2, c, w) @ v
        window = arm["majority"]["frequency"]
        inside = (e >= window.low) & (e <= window.high)
        assert np.count_nonzero(inside) == arm["rank"] == 2
        assert np.sum(a[inside]**2) >= arm["majority"]["weight_at_least"]
        assert .4 < arm["joint_unfiltered"] < 1.
        assert arm["matched_arrival"] > .34
        for t in arm["duration"]:
            actual = abs(a @ (np.exp(-1j*t*e)*b))**2
            assert arm["matched_arrival"] < actual < 1.


def test_full_spin_recovery_and_missed_appointment():
    t = panel(hopping(load_sphere(1)), HOMES, 2)
    short_tick = clock(t)["receiver_tick"]
    assert short_tick.low < .0125 < short_tick.high
    tick = comparison(t, .0125)["tick_envelope"]
    assert tick.low < .0125 < tick.high
    h = reduced(t, Repair())
    assert h.shape == (4368, 4368)
    assert abs(h-h.getH()).max() < 1e-13
    a, b = spin_launches(0), spin_launches(2)
    np.testing.assert_allclose(a.T @ a, np.eye(8), atol=1e-14)
    np.testing.assert_allclose(a[:, 0], launch(2, 0, -1, -1))
    e, v = bottom(h, seed=1729)
    early, _ = appointment(h, e, v, tick, EARLY)
    assert early["spin_up_upper"] < .026
    assert WINDOW.low <= early["duration"].low <= early["duration"].high <= WINDOW.high
    shared, _ = at_duration(h, e, v, WINDOW)
    assert shared["spin_up_upper"] < .027
    late, matrix = appointment(h, e, v, tick, LATE)
    assert late["joint_throughout"] > .58
    assert late["spin_up_upper"] < .052
    assert late["success_lower"] > .28 and late["conditional_fidelity"] > .96
    k = recovery(matrix)
    forecast = predict(late["success_lower"], late["conditional_fidelity"])
    assert forecast["detect_with_probability_at_least"] == .99
    # Challenge both advertised bases with the worst singular directions of
    # several coherent errors acting on the incoming spin amplitudes.
    rng = np.random.default_rng(4332)
    for _ in range(6):
        x, y = rng.normal(size=(2, 8, 8))
        perturbation = np.linalg.qr(x+1j*y)[0]*late["error"]
        channel = k @ (matrix+perturbation)
        p = np.linalg.norm(channel)**2/8
        agree = sum(np.linalg.norm(np.diag(u.T @ channel @ u))**2 for u in bases())/16
        assert p-16*(p-agree) >= forecast["mean_at_least"]
    assert np.linalg.norm(k, 2) <= 1.+1e-12
    np.testing.assert_allclose(k @ matrix, late["least_amplitude"]*np.eye(8), atol=1e-13)
    # Check the approximation at a short appointment where direct evolution is cheap.
    short, approx = appointment(h, e, v, tick, 1.)
    actual = b.T @ expm_multiply(-1j*short["receiver_ticks"]*.0125*h, a)
    aligned = actual*np.exp(.5j*(e[0]+e[-1])*sum(short["duration"])/2)
    assert np.linalg.norm(approx-aligned, 2) < short["error"]
    # If timing precision is lost, the claim must disappear.
    loose, _ = appointment(h, e, v, Band(.01249, .01251), LATE)
    assert loose["success_lower"] == 0 and "conditional_fidelity" not in loose
    with pytest.raises(ValueError):
        appointment(h, e, v, tick, np.nan)


def test_long_clock_with_count_uncertainty():
    t = panel(hopping(load_sphere(1)), HOMES, 2)
    m = pilot(t)
    for tick in (.0125, .01123, .01314):
        out = comparison(t, tick)
        assert out["shots_per_axis"] == 49762
        data = np.array(out["x_minus_y_home"])
        # With q zero the opposite parity evolves by the inverse of the first.
        n = SHIFTS[10]
        up = expm_multiply(-1j*n*tick*t, np.eye(6)[:, 4])[4:]
        down = expm_multiply(1j*n*tick*t, np.eye(6)[:, 4])[4:]
        xy = np.vdot(down, up)
        np.testing.assert_allclose(data[10], (xy.real, xy.imag,
                                   (np.linalg.norm(up)**2+np.linalg.norm(down)**2)/2),
                                   atol=1e-12)
        bound = out["tick_envelope"]
        assert bound.high-bound.low < 8e-11
        biased = np.clip(data+.019*(-1.)**np.arange(len(data))[:, None], [-1, -1, 0], 1)
        fitted = infer(m, biased, .02)
        assert bound.low <= fitted.low <= tick <= fitted.high <= bound.high
    data[0] = (-1., 0., 1.)
    with pytest.raises(ValueError):
        infer(m, data, .02)
    with pytest.raises(ValueError):
        comparison(t, .03)
