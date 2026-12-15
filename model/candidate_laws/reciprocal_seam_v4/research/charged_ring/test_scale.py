"""One-charge comparisons with independent false-positive and uncertainty checks."""

from math import pi, sqrt

import numpy as np
import pytest
from scipy.linalg import expm

from . import clock, pulse
from .release import EYE, RATE, Ring, infer, residual, wave
from .wiring import fields


@pytest.mark.parametrize("layout,denom", (("paired", 324), ("rim", 156), ("opposite", 204)))
@pytest.mark.parametrize("parity", (0, 1))
def test_store_and_clock_are_independent_of_motion(layout, denom, parity):
    s = Ring(parity, layout=layout)
    fit = infer(s.motion())
    lo, hi = fit["pair"]
    assert lo < 2/denom < hi
    # Compare exact electric records at all stops before the spectral measurement.
    words = fields(parity, layout)
    cost = [w.dot(w)/108 for w in words]
    assert all(cost[i] == cost[i % 2] for i in range(12))
    assert (cost[parity]-cost[1-parity])*denom == 2
    for seat in (0, 1):
        v = wave(seat)
        assert np.linalg.norm(s.h @ v - (float(cost[seat])+2*RATE)*v) < 1e-14
    bills = [s.weigh(parity, store) for store in (12, 13)]
    assert abs(bills[0]["raw"][0]-bills[1]["raw"][0]) > .16
    for result in bills:
        np.testing.assert_allclose(result["signed_cost"], 1/denom, rtol=0, atol=4e-15)
    for record in clock.measure(s)["readings"]:
        target = (1 if parity == record["seat"] else -1)/denom
        for key in ("inferred", "sampled"):
            lower, upper = record[key]
            assert lower < target < upper and lower*upper > 0
    v = s.spectators(parity)
    assert residual(s.h, v + [wave(0), wave(1)]) < 1e-11


def test_clock_rejects_alias_loss_and_detuning():
    s = Ring()
    with pytest.raises(ValueError, match="ambiguous"):
        clock.read({256: clock.banks(s, 1, 12, 256)}, 1e-10)
    p = clock.banks(s, 1, 12, 1)
    p[0] = .5
    with pytest.raises(ValueError, match="visibility"):
        clock.read({1: p}, 1e-10)
    # Detune only the charged actuator. Neither static calibration follows it.
    changed = Ring(gain=RATE*.99)
    moving = infer(changed.motion())
    assert moving["pair"][0] < 2/324 < moving["pair"][1]
    result = clock.measure(changed)["readings"][1]
    assert result["sampled"][1] < 0
    # Remove the field price or the exchange while keeping the ports.
    for modified in (Ring(price=0), Ring(gain=0)):
        with pytest.raises(ValueError):
            infer(modified.motion())


@pytest.mark.parametrize("parity", (0, 1))
def test_held_out_pulse(parity):
    s = Ring(parity)
    data = pulse.compare(s, parity)
    for row in data:
        prediction = row["prediction"]
        for key, charge in (("extra", -1), ("hole", 1)):
            bank = row[key]
            assert abs(bank["charge"]-charge) < 1e-12
            assert abs(bank["store"]+charge) < 1e-12
            for port in ("home", "opposite"):
                assert abs(bank[port]-prediction[port]) < prediction["radius"]
            for launch in ("ref", "signal"):
                loads = bank[launch]
                assert max(loads) < 1+1e-12 and abs(sum(loads)-7) < 1e-12
    assert data[2]["extra"]["home"] == pytest.approx(.431201495)
    # A missing pulse preserves the two input motion rates and fails at count 1.
    expected = data[1]["prediction"]
    idle = expm(-1j*s.h) @ wave(parity)
    assert abs(abs(idle[parity])**2-expected["home"]) > .16


def test_ordinary_work_and_the_trace_reference():
    s = Ring()
    diagonal = np.diag(s.h)
    # Check a coherent port with two independent spectators.
    sharp = (EYE[2] + EYE[3])/sqrt(2)
    v = [sharp, EYE[8], EYE[11]]
    expected = sum(np.vdot(x, s.h @ x).real for x in v)
    assert sum(s.work(v)) == pytest.approx(expected)
    assert sum(s.work([sharp])) == pytest.approx(diagonal[:12].mean()-pi/4)
    assert abs(sum(s.work([wave(1)]))-diagonal[:12].mean()-1/324) < 1e-14
    with pytest.raises(ValueError):
        s.work([sharp, sharp])


def test_loading_offset_is_observable_but_cancels_from_the_relative_clock():
    s = Ring()
    before = s.weigh(1)
    # A controller pays a uniform extra price per ring occupant, idle or exposed.
    offset = 1/100
    loading = np.diag([offset]*12+[0., 0.])
    for t in (1, 16, 256):
        raw = clock.banks(s, 1, 12, t)
        plus = clock.interfere(expm(-2j*t*(s.h+loading)), wave(1), EYE[12])
        idle = expm(-1j*t*(s.idle+loading))
        after = np.array([plus, clock.interfere(idle, EYE[0], EYE[12]),
                          clock.interfere(idle, EYE[1], EYE[12]), raw[3]])
        assert np.linalg.norm(raw[0]-after[0]) > .01
        a, b = raw @ clock.PHASES, after @ clock.PHASES
        assert abs(a[0]/a[1:].prod()-b[0]/b[1:].prod()) < 2e-12
    assert before["raw"][1] < 0 < before["signed_cost"][1]
