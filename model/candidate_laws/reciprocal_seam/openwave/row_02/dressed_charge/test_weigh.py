"""Numerical cross-checks with direct exponentiation in the original field frame."""

import json

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    clock, release, spectrum, weigh,
)


def oscillator(n=32):
    a = np.diag(np.sqrt(np.arange(1, n)), 1)
    potential = np.array([0., .08])
    frequencies = np.array([1.7])
    kick = np.array([.22])
    d = expm(kick.item()*(a.T-a))
    site = frequencies.item() * a.T @ a + .5 * np.eye(n)
    h = np.block([[site, -d.T/2], [-d/2, site + potential[1]*np.eye(n)]])
    return h, potential, frequencies, [(0, 1, kick)]


def test_unbounded_remainder_and_home_line():
    h, v, nu, links = oscillator()
    energies, vectors = np.linalg.eigh(h)
    a, b = release.compression(v, nu, links)
    take = np.eye(len(h))[[0, 1, len(h)//2, len(h)//2+1]]
    np.testing.assert_allclose(a.toarray(), take @ h @ take.T, atol=1e-13)
    np.testing.assert_allclose(b.toarray(), take @ h @ h @ take.T - (a @ a).toarray(),
                               atol=1e-13)
    report, columns = release.enclose(v, nu, links, eta=.1, home=0)
    for key, value in zip(("ground", "first", "input_weight"),
                          (energies[0], energies[1], vectors[0, 0]**2)):
        assert report[key][0] <= value <= report[key][1]
    cross = columns.ravel() @ take @ vectors[:, 0]
    assert 1-cross**2 <= report["detector_error"]**2


def test_midpoint_dimer_and_displaced_vacuum_input():
    h, v, nu, links = oscillator()
    values, states = np.linalg.eigh(h)
    lines, floor = spectrum.spectrum(nu, links[0][2], v[1], degree=6)
    assert values[2] >= floor
    for i, line in enumerate(lines):
        assert abs(values[i]-line["energy"]) <= line["residual"]
        assert abs(states[0, i]**2-line["input_weight"]) <= line["sine_error"]
        assert abs((states[len(h)//2:, i]**2).sum()-line["at_13"]) <= line["sine_error"]
    with pytest.raises(ValueError, match="unresolved"):
        spectrum.spectrum(nu, links[0][2], v[1], gain=3.)


def test_shell_recursion_dominates_direct_centered_moments():
    h, v, nu, links = oscillator()
    p = np.eye(len(h))[0]
    for n in range(1, 9):
        p = h @ p - 3*p
        upper = clock.alias_weight(v, nu, links, 1., 0, 18., order=n)
        assert p @ p / 15**(2*n) <= upper + 1e-24


def test_fixed_total_booking_has_the_stated_herald_law():
    h, v, nu, links = oscillator()
    report, columns = release.enclose(v, nu, links, home=0)
    result = clock.filter_readings(report, columns, v, nu, links, 1., 0,
                                   np.array([True, False]), periods=64)
    values, states = np.linalg.eigh(h)
    tune = result["tune_relative_to_parked"] + v[0]
    register = np.arange(result["durations"])
    phase = np.exp(-1j*clock.H*np.outer(values-tune, register))
    weight = states[0]**2 * abs(phase.mean(axis=1))**(2*result["repetitions"])
    lo, hi = result["herald_probability"]
    assert lo <= weight.sum() <= hi
    assert weight[1:].sum()/weight.sum() <= result["conditional_excited_weight_bound"]


def test_registration_and_energy_origin():
    _, v, nu, links = oscillator()
    r, x = release.enclose(v, nu, links, home=0)
    moved, y = release.enclose(v+2.7, nu, links, home=0)
    for key in ("ground", "first"):
        np.testing.assert_allclose(moved[key], np.array(r[key])+2.7)
    np.testing.assert_allclose(moved["input_weight"], r["input_weight"])
    np.testing.assert_allclose(abs(x), abs(y), atol=1e-13)
    with pytest.raises(ValueError):
        release.enclose(v, nu, links, gain=-1.)
    with pytest.raises(ValueError):
        release.enclose(v, nu, links, eta=1e-7)


def test_real_matching_meter_and_parallel_contacts():
    bank = np.array([0, 1, 0, 1, 1])
    bonds = [(0, 1), (0, 1), (3, 0), (1, 2), (2, 4)]
    panels = weigh.matchings(bank, [(i, j, None) for i, j in bonds])
    assert len(panels) == 3
    assert sorted(e for panel in panels for e in panel) == [(0, 1), (0, 1), (0, 3), (2, 1), (2, 4)]
    for panel in panels:
        assert len({endpoint for edge in panel for endpoint in edge}) == 2*len(panel)


def test_resolved_support_control_on_deposited_readings():
    data = json.loads(weigh.RECEIPT.read_bytes())
    base, moved = data["base"], data["relocated_partner"]
    assert base["filter"]["held_position_probability"][1] < .035
    assert moved["filter"]["held_position_probability"][0] > .49
    low, high = base["recoil"], moved["recoil"]
    assert (low["signed_current_half_difference"][1]+low["half_difference_counting_error"]
            < high["signed_current_half_difference"][0]-high["half_difference_counting_error"])
    for r in (low, high, data["half_gain"]["recoil"]):
        assert r["current_total_variation_lower"] > r["sampled_conserved_meter_upper"]
    dimer = data["dimer"]
    a, b = (dimer[name]["lines"][0] for name in ("principal", "turn_plus_one"))
    assert a["energy"]+a["residual"] < b["energy"]-b["residual"]
