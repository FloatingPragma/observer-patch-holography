import copy
import json
from math import asin, cos, log, sin, sqrt
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing.force_and_parity.read import hand_angle, read


def record():
    return json.loads(Path(__file__).with_name("counts.json").read_bytes())


def test_independent_continuous_dwell_and_clock():
    data = record()
    shots = data["shots_per_detector"]
    radius = sqrt(log(2*94/.01)/(2*shots)) + 2**-32
    for name, gain in (("neutral", 1), ("field", .5), ("strong_field", 1.5)):
        for row in data["hands"][name]:
            t = row["bookings"]/256
            for key, f in (("cosine", cos), ("sine", sin)):
                assert abs(row[key]/shots - (1+f(gain*t))/2) < radius
    for panel in data["panels"]:
        gain = .5 if panel["name"] == "half_exchange" else 1
        parity = {"upper": -1, "scrambled": 0}.get(panel["name"], 1)
        initial = np.array([[1, parity], [parity, 1]])/2
        for bank in panel["readings"]:
            f, g = bank["flux"]
            bias = (g*g-f*f)/18
            hamiltonian = np.array([[0, -gain/2], [-gain/2, bias]])
            u = expm(-1j*panel["bookings"]*hamiltonian/256)
            final = u @ initial @ u.conj().T
            for key, p in (("arrivals", final[1, 1].real), ("odd", .5-final[0, 1].real)):
                assert abs(bank[key]/shots-p) < radius
    result = read(data)
    for name, expected in (("ordinary", 2), ("larger_force", 2), ("half_exchange", 4), ("upper", -2)):
        for result_at_dwell in result[name].values():
            lo, hi = result_at_dwell["mass"]
            assert lo < expected < hi
    assert result["half_exchange"][640]["mass"][0] > result["ordinary"][640]["mass"][1]


def test_detector_and_booking_controls():
    data = record()
    for mutate in (
        lambda r: r["panels"].pop(),
        lambda r: r["panels"].append(r["panels"][0]),
        lambda r: r["hands"]["neutral"].pop(3),
        lambda r: r["hands"]["field"][2].update(
            cosine=data["shots_per_detector"]//2, sine=data["shots_per_detector"]//2
        ),
        lambda r: r["panels"][0]["readings"].reverse(),
        lambda r: r["panels"][0]["readings"][0].update(arrivals=data["shots_per_detector"]),
        lambda r: r["panels"][0]["readings"][0].update(odd=-1),
        lambda r: r["panels"][-1]["readings"][0].update(odd=0),
    ):
        damaged = copy.deepcopy(data)
        mutate(damaged)
        with pytest.raises(ValueError):
            read(damaged)


def test_clock_requires_one_rate_across_the_whole_doubling_sequence():
    n = 2**19
    radius = sqrt(log(2*94/.01)/(2*n)) + 2**-32
    err = asin(2*sqrt(2)*radius)

    def clock(drift):
        readings = []
        phase = .1
        for i in range(9):
            readings.append({"bookings": 2**i, "cosine": round(n*(1+cos(phase))/2),
                             "sine": round(n*(1+sin(phase))/2)})
            phase = 2*phase + drift
        return readings

    # This consistent hand wraps several times; the half-angle per pulse is .05.
    lo, hi = hand_angle(clock(0), n, radius)
    assert lo < .05 < hi
    # Each new interval overlaps the double of the immediately previous one
    # (2.6 errors < 3 errors), but their joint intersection is empty.
    with pytest.raises(ValueError, match="No common clock rate"):
        hand_angle(clock(2.6*err), n, radius)


def test_rest_energy_offset_and_exact_digital_alias():
    # Both counterexamples hold for arbitrary coherent detector inputs, even
    # before the output is reduced to the measured two binary marginals.
    h = 1/256
    x = np.array([[0, 1], [1, 0]])
    electric = np.diag([1, np.exp(-1j*1.5*h)])
    def gate(j):
        half = expm(1j*j*h*x/4)
        return half @ electric @ half

    np.testing.assert_allclose(gate(1), gate(1+4*np.pi/h), atol=1e-14)
    state = np.array([[.4, .2+.1j], [.2-.1j, .6]])
    for bias in (-1.5, .5):
        generator = -.5*x + np.diag([0, bias])
        evolved = []
        for offset in (0, 7.25):
            u = expm(-1j*2.5*(generator + offset*np.eye(2)))
            evolved.append(u @ state @ u.conj().T)
        np.testing.assert_allclose(*evolved, atol=1e-13)


def test_finite_step_axis_ratio_from_both_detector_projectors():
    # A coarse pulse separates the exact split-gate relation from the
    # continuous approximation D/L = J/|delta| used in the fine-step limit.
    h, gain, bias = .8, 1.3, .9
    swap = np.array([[0, 1], [1, 0]])
    receive = np.diag([0, 1])
    half = expm(1j*gain*h*swap/4)
    for parity in (-1, 1):
        state = (np.eye(2) + parity*swap)/2
        opposite = np.eye(2)-state
        for bookings in (1, 4, 9):
            arrivals, flips = [], []
            for sign in (-1, 1):
                step = half @ expm(-1j*sign*bias*h*receive) @ half
                u = np.linalg.matrix_power(step, bookings)
                out = u @ state @ u.conj().T
                arrivals.append(np.trace(receive @ out).real)
                flips.append(np.trace(opposite @ out).real)
            ratio = parity*(arrivals[0]-arrivals[1])/sum(flips)
            assert abs(2*asin(ratio*np.tan(bias*h/2))/h - gain) < 1e-12
            assert abs(ratio - gain/bias) > .05
