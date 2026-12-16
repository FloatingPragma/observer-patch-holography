"""Distinguish the switched field budget from the stationary comparison."""

from fractions import Fraction as F

import numpy as np
import pytest
from scipy.linalg import expm

from .........openwave.row_26 import q_load
from . import bath, hold, load, read, strokes


@pytest.mark.parametrize("rim", hold.RIMS)
def test_complete_records(rim):
    chart, gates, *_ = read.apparatus()
    raw = strokes.Strokes(chart, gates, rim)
    held = load.solve(chart, gates, rim)
    for key in read.LOAD:
        for t in (1, 2, 3, 4, 17):
            assert abs(raw.correlation(key, True, t)-held[key].phase(t)) < 2e-12
    if rim in ("fixed", "omit"):
        modes = bath.resolve(chart, gates, rim == "fixed")
        for key, sign in read.LOAD.items():
            field = modes.spectrum(sign)
            for t in (1, 2, 3, 4, 17):
                assert abs(raw.correlation(key, False, t)-field.phase(t)) < 2e-12


def test_number_basis_phase_including_zero_point():
    # Build the two shear unitaries, avoiding the classical overlap formula.
    k = .83
    scale = np.sqrt(1-k*k/4)
    a = np.diag(np.sqrt(np.arange(1, 96)), 1)
    unit = np.sqrt(27*k/scale)
    e = unit*(a+a.T)
    y = unit*(1j*scale*(a.T-a)+k*(a.T+a)/2)
    single = expm((-1j/108)*(y @ y)) @ expm((-1j/108)*(e @ e))
    omega = 2*np.arcsin(k/2)
    for drive in (e, y):
        v = expm(-1j*drive/9)[:, 0]
        for t in (1, 4):
            observed = np.vdot(v, np.linalg.matrix_power(single, t) @ v)
            vacuum = np.linalg.matrix_power(single, t)[0, 0]
            assert abs(vacuum-np.exp(-.5j*t*omega)) < 1e-12
            number = (unit/9)**2
            assert abs(observed/vacuum-np.exp(number*(np.exp(-1j*t*omega)-1))) < 1e-12


def test_mixed_costs_without_charge_reference():
    data = strokes.run()
    original = q_load.report()
    assert data["manifest"] == original["manifest"]
    for key, low, high in (("pulse", F(4177, 10**6), F(4219, 10**6)),
                           ("held", F(947, 10**7), F(959, 10**7))):
        part = data[key]
        for row in part["control"].values():
            assert sum(row["switches"]) == 0
        assert part["centred_mixed"] == [0, 0]
        a, b = part["principal_mixed"]
        assert low < a < b < high
        assert 0 < part["resolution"] < low/100
        assert strokes.error(key == "held", F(0)) == 0
        assert strokes.error(key == "held", F(2, 10**6)) > 2*part["resolution"]
        if key == "pulse":
            # The withdrawal uses the negative of the second pulse.
            lo, hi = original["mixed_cost_over_AB_phase"]["remote"]["principal"]
            assert -hi/6 <= a < b <= -lo/6


def test_switched_recombination_energy():
    chart, gates, *_ = read.apparatus()
    for key, source in load.solve(chart, gates, "double").items():
        field = source.field
        # With one field write the first free shear changes only the
        # magnetic coordinate before the electric drift. The full
        # overlap differs from either gate's centred energy.
        response = source.phase(1)
        first, second = strokes.switched_work(field, source.static, response, 1)
        expected = 1/12 if key == "pair" else 1/24
        assert abs(first-expected) < 1e-12
        assert abs(first+second) > 0
        assert abs(first-(field.energy().real+source.static)/2) > 1e-3
        undone = strokes.switched_work(field, source.static, 1, 0)
        assert abs(sum(undone)) < 1e-12
