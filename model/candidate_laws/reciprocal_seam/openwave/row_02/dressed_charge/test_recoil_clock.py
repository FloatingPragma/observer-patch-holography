"""Check the kick with scalar bookings and the shell comparison with local rays."""

from math import cos, hypot, pi, sin, sqrt

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    impulse, native_arm as source, recoil_clock as rc,
)


def test_native_voltage_and_custody():
    path, _ = source.source()
    initial = source.launches(False, True)[0]
    ordinary, tilt, action, neutral, conversion = impulse.programme()
    field = {**initial.flux, (333, 335): 0}
    labels = {**initial.labels, 335: source.U}
    route = source.transpose((2669, *path, 335))

    def step(i, j):
        e = (i, j) if (i, j) in field else (j, i)
        sign = 1 if e == (i, j) else -1
        t = swap_term(labels[i], labels[j], sign*field[e])
        field[e], labels[i], labels[j] = sign*t.flux, t.left, t.right
        return sum(x*x for x in field.values())

    for k, site in enumerate(path):
        if k:
            step(path[k-1], site)
        assert labels[site] == source.L
        before = labels.copy(), field.copy()
        charge = sum(step(i, j) for i, j in route)
        assert sum(x*x for x in field.values()) == tilt[k] == ordinary[k]+261-6*k
        assert charge+sum(step(i, j) for i, j in route[::-1]) == action[k]
        assert before == (labels, field)
        send = source.transpose((2682, *path[:k+1]))
        total = sum(step(i, j) for i, j in send)
        assert labels[site] == source.U and labels[2682] == source.L
        assert sum(x*x for x in field.values()) == neutral[k] == 247
        assert total+(131-len(send))*247 == conversion[k]
        for i, j in send[::-1]:
            step(i, j)
        assert before == (labels, field)


def test_additive_phase_and_nonadditive_clock():
    for upper in (False, True):
        for n in (1, 9, 18):
            np.testing.assert_allclose(impulse.pulse(n, upper), np.exp(1j*impulse.SITE*n/18),
                                       rtol=0, atol=1e-14)
        np.testing.assert_allclose(impulse.pulse(9, upper)**2, impulse.pulse(18, upper))
    with pytest.raises(ValueError):
        impulse.pulse(19)
    with pytest.raises(ValueError):
        rc.infer(.1, 0.)


def test_open_rays_against_interior_solution_and_clock_precision():
    m = 1/24
    for row in rc.run(rc.Meter()):
        p = row["holds"]/18
        g = row["gain"]*sin(p)
        energy = hypot(m, g)
        assert sin(3*energy)**2*g/energy > .0124
        expected = dict(neutral=sin(p), kinetic=energy-m, speed=cos(p),
                        velocity=row["gain"]*g*cos(p)/energy)
        for key, value in expected.items():
            assert row[key] == pytest.approx(value, abs=1e-11)
        # A local energy offset cancels within each comparison.
        assert 0 < 3*expected["kinetic"] < 3*sin(p) < pi
        ratio = row["velocity"]/row["speed"]
        assert ratio == pytest.approx(row["gain"]*g/energy, abs=1e-11)


def test_two_held_transfers_and_gain_control():
    meter = rc.Meter(np.random.default_rng(2669335))
    data = rc.run(meter)
    assert meter.settings == 48 and meter.failures > rc.SHOTS
    for measured, ideal in zip(data, rc.run(rc.Meter()), strict=True):
        for key in ("neutral", "kinetic"):
            assert abs(measured[key]-ideal[key]) < rc.K_ERROR
        for key in ("speed", "velocity"):
            assert abs(measured[key]-ideal[key]) < .0031
    low, high = data[0]["matched"]
    for row in data[::2]:
        assert row["matched"][0] < 1/24 < row["matched"][1]
        lower = (row["speed"]-.0031)*(row["neutral"]-rc.K_ERROR)/(high+row["kinetic"]+rc.K_ERROR)
        upper = (row["speed"]+.0031)*(row["neutral"]+rc.K_ERROR)/(low+row["kinetic"]-rc.K_ERROR)
        assert lower < row["velocity"]+.0031 and upper > row["velocity"]-.0031
    assert 2*data[2]["neutral"]-data[4]["neutral"]-3*rc.K_ERROR > .117
    for group, key in [(data[::2], "linear"), (data[1::2], "matched")]:
        assert all(a[key][1] < b[key][0] for a, b in zip(group, group[1:]))
