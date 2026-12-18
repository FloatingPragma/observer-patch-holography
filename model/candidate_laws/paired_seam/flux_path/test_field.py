"""Check both orientations, spectra, independent charge controls and screening."""

from dataclasses import astuple, replace
from math import hypot

import numpy as np
import pytest
from scipy.sparse.linalg import eigsh

from ..cell import weights
from ..conversion import read, trial
from ..local_clock.panel import Layout, Panel
from ..sector import Law, Pair
from .inference import operator, predict, screening_trial, slopes, threshold, zero_field_floor
from .release import Booking, Circuit, booking, release
from .spectrum import detect, probabilities


def calibration(error=0.0):
    return read({block: trial(Law(), block, 0.20) for block in weights()}, error)


def test_closed_return_and_address_failures():
    plan = booking(-1)
    assert plan.audit() == -1 and plan.origin == 126
    assert len(plan.circuit.active) == 24 and len(plan.copies) == 46
    with pytest.raises(ValueError, match="nonreciprocal"):
        replace(plan, copies=plan.copies[:-1] + ((-1, -1),)).audit()
    with pytest.raises(ValueError, match="unclosed"):
        replace(plan, origin=2080).audit()
    with pytest.raises(ValueError, match="centred"):
        Pair(Law(), "colour", 2, closed=False, background=-7)
    with pytest.raises(ValueError, match="cut"):
        Pair(Law(), "colour", 5, closed=True, background=1)


@pytest.mark.parametrize("modulus", (13, 17, 23, 41))
def test_flat_orientation_is_unique_and_the_other_charge_is_unstable(modulus):
    for q in (2, -3, 1):
        m = modulus // 2
        fields = [e for e in range(-m, m + 1) if slopes(e, q, modulus)[0] == 0]
        field, = fields
        assert (2 * field + q) % modulus == 0
        reverse = slopes(field, q, modulus)[1]
        if q == 2:
            assert field == -1 and reverse == 4
        else:
            assert reverse < 0
    assert slopes(-1, -3, modulus) == (7.5, 1.5)


@pytest.mark.parametrize("field", (-1, 0, 1))
def test_flux_signs_and_independent_grid_generator(field):
    law = Law(hop=0.95, imbalance=1.2, electric=0.73)
    n = 9
    pair = Pair(law, "colour", n, closed=False, background=field)
    predicted = operator(n, field, law.hop, law.imbalance, law.electric)
    assert np.max(abs((pair.h - predicted).toarray())) < 1e-12
    divergence = np.diff(np.pad(pair.flux, ((0, 0), (1, 1)), constant_values=field), axis=1)
    assert np.array_equal(divergence, 2 * (np.eye(n)[pair.a] - np.eye(n)[pair.b]))


def test_withhold_every_sign_and_flip_the_field():
    controls = []
    for field in (-1, 0, 1):
        plan = booking(field)
        clock, actual = release(plan, 4)
        assert abs(sum(astuple(actual)) - 1) < 1e-12
        exact = predict(plan, clock, calibration())
        assert np.max(abs(np.array(astuple(exact.centre)) - astuple(actual))) < 1e-10
        result = predict(plan, clock, calibration(1e-5), 1e-5)
        assert result.stop.low < 4 < result.stop.high
        assert result.error < 0.164
        controls.append((actual, result))
    (negative, a), (zero, b), (positive, c) = controls
    assert negative.forward > 0.44 and zero.forward < 2e-5
    assert abs(negative.forward - positive.reverse) < 1e-10
    assert a.bound("forward").low > max(b.bound("forward").high, c.bound("forward").high)
    assert c.bound("reverse").low > b.bound("reverse").high
    with pytest.raises(ValueError):
        predict(plan, clock, calibration(1e-5), 0.2)


def test_finite_path_energy_and_separation():
    estimate = calibration(1e-5)
    previous = 1
    for level in (1, 2, 3):
        plan = booking(-1, level)
        edge = threshold(plan, estimate)
        n = len(plan.circuit.active)
        pair = Pair(Law(), "colour", n, closed=False, background=-1)
        vals, vecs = eigsh(pair.h, k=1, which="SA", v0=pair.ket(0, 0).real, tol=1e-11)
        line = 2 * hypot(4, 1) + vals[0]
        assert edge.lowest_finite.low <= line <= edge.lowest_finite.high
        assert vals[0] > -3
        val = float((vecs[pair.a == pair.b, 0]**2).sum())
        assert 0 < val < previous
        previous = val
    assert previous < 0.006
    # A different conserved sector can discharge the field on a long path.
    assert screening_trial(booking(-1, 4), estimate).high < -22
    with pytest.raises(ValueError, match="field-reversing"):
        threshold(booking(0), estimate)


def test_full_fermion_check_of_the_local_number_pulse():
    # Keep one contact active on the same closed wiring.
    path = booking(-1)
    owners = path.circuit.active
    wire = Circuit(owners[:2], owners[1:] + path.circuit.return_path[1:], 2)
    small = Booking(wire, path.copies, owners[0])
    measured = probabilities(small, length=20)
    p = Panel(Layout(wire.active, (0,)), "colour")
    # Panel orients its field from child to parent, opposite to the path.
    # The change of e^2/2 on adding +1 relative to the reference is e.
    matrix = p.h.toarray() + np.diag(p.fields[:, 0])
    values, vectors = np.linalg.eigh(matrix)
    lower = np.eye(p.size)[0]
    for create in p.creation:
        lower -= create @ lower / (4 + hypot(4, 1))
    lower /= np.linalg.norm(lower)
    assert np.linalg.norm(matrix @ lower + 2 * hypot(4, 1) * lower) < 1e-12
    number = p.z[:, 0] + 1
    for sign, record in ((1, measured.plus), (-1, measured.minus)):
        state = np.exp(-1j * sign * np.pi * number / 4) * lower
        for j, entry in enumerate(record):
            propagated = vectors @ (np.exp(-1j * 0.025 * j * values) * (vectors.T @ state))
            assert abs(entry - number @ (abs(propagated)**2) / 2) < 1e-12


def test_local_frequency_window_and_a_null_on_the_same_wiring():
    err = 1e-5
    estimate = calibration(err)
    plan = booking(-1)
    samples = probabilities(plan)
    result = detect(plan, samples, estimate, err)
    assert result.minimum_weight > 0.001
    assert result.step.low < 0.025 < result.step.high
    edge = threshold(plan, estimate).lowest_finite
    assert result.frequency.low < edge.low < edge.high < result.frequency.high
    assert result.frequency.high < zero_field_floor(estimate)
    zero = booking(0)
    assert detect(zero, probabilities(zero), estimate, err).minimum_weight == 0
    with pytest.raises(ValueError, match="aliases"):
        detect(plan, probabilities(plan, step=0.04, length=10), estimate, err)
