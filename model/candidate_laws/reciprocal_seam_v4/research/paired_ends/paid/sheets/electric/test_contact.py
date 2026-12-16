"""Check a physical cut on the full Fock space and an independent 32-seat replay."""

from dataclasses import replace
import json

import numpy as np
import pytest
from scipy.linalg import block_diag, expm

from .... import guide
from ... import spatial
from ...read import Unresolved, intersects
from .. import Q, T, bench
from . import CONTACT, PHASES, TIMES, TRIALS, UNIT, contact, read
from .__main__ import encode, run


def annihilator(size, seat):
    a = np.zeros((2**size, 2**size))
    for j in range(2**size):
        if j & (1 << seat):
            low = j & ((1 << seat)-1)
            a[j-(1 << seat), j] = (-1)**low.bit_count()
    return a


@pytest.mark.parametrize("side", (1, -1))
@pytest.mark.parametrize("state", ("sea", "loaded", "empty"))
def test_full_occupied_echo(side, state):
    # Include the terms of both signs, a nonzero stock fee and an
    # unequal weight on each line. Build all 16 fermion configurations.
    e = np.array([.31, .75, -.31, -.75])
    weight = np.array([.17, .28, .36, .19])
    selected = 0 if side == 1 else 2
    spec = contact.Spectrum(e, weight, e < 0, selected, .01, np.ones(6))
    seat = sum(np.sqrt(x)*annihilator(4, i) for i, x in enumerate(weight))
    n = seat.T @ seat
    eye = np.eye(16)
    prices = np.array([sum(x+.11 for i, x in enumerate(e) if j & (1 << i))
                       for j in range(16)])
    qubit = np.array([[1., 1.], [1., -1.]])/np.sqrt(2)
    transform = np.kron(qubit, eye)
    turns = []
    for field in (0, 3):
        cut = field*eye-3*n
        turns.append(expm(-1j*CONTACT*(cut @ cut)/108))
    unitary = transform @ block_diag(*turns) @ transform.T
    initial = 0 if state == "empty" else 12
    if state == "loaded":
        initial ^= 1 << selected
    wave = unitary[:, initial]
    flip = np.linalg.norm(wave[16:])**2
    assert flip == pytest.approx(contact.flip_probability(), abs=1e-14)
    if state != "empty":
        rates, mean = contact.work(spec, state)
        conditional = abs(wave[16:])**2/flip
        assert mean == pytest.approx((prices-prices[initial]) @ conditional, abs=1e-14)
        expected = np.zeros_like(rates)
        for gain, amount in zip(prices-prices[initial], conditional):
            if amount > 1e-25:
                expected[round(gain*UNIT)] += amount
        np.testing.assert_allclose(rates, expected, atol=1e-13)
    observed = contact.echoes(spec, state, .5)
    for i, t in enumerate(TIMES):
        for j, phase in enumerate(PHASES):
            delay = np.r_[np.exp(-1j*t*(prices+.5)), phase*np.exp(-1j*t*prices)]
            final = unitary.conj().T @ (delay*wave)
            assert observed[i, j] == pytest.approx(np.linalg.norm(final[16:])**2, abs=1e-13)


def test_tap_by_unreduced_charged_propagation():
    a = bench.Array()
    spec = contact.spectrum(a, 1, 1)
    occupied = np.zeros(len(TIMES), complex)
    vacant = np.zeros(len(TIMES), complex)
    norm = 0.
    # Directly launch into one component. Sum the matrices at the
    # signed surface harmonics without using the reversal reduction.
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            p = (Q*(51*i-34*j)+2*np.pi*np.arange(124))/124
            h = np.array([spatial.spatial(8, [Q*i, Q*j, z], spatial.SLOPE) for z in p])
            energy, states = np.linalg.eigh(T*h)
            weight = abs(states[:, 0, :])**2/(124*(2+2*abs(i))*(2+2*abs(j)))
            phase = np.exp(-1j*np.outer(TIMES, energy.ravel()))
            occupied += phase.conj() @ (weight*(energy < 0)).ravel()
            vacant += phase @ (weight*(energy > 0)).ravel()
            norm += np.sum(weight*(energy < 0))
    assert norm == pytest.approx(.5, abs=1e-14)
    np.testing.assert_allclose(4*occupied*vacant, contact.characteristic(spec, "sea"),
                               atol=2e-13, rtol=0)


def test_folded_echo_cannot_replace_absolute_work():
    spec = contact.spectrum(bench.Array(), -1, 2)
    lifted = replace(spec, energy=spec.energy+4*np.pi*np.sign(spec.energy))
    for state in ("loaded", "sea"):
        np.testing.assert_allclose(contact.echoes(spec, state, .5),
                                   contact.echoes(lifted, state, .5), atol=1e-13, rtol=0)
    assert contact.work(spec, "sea")[0][38] > 4e-7
    with pytest.raises(ValueError, match="reserve"):
        contact.work(lifted, "sea")
    # Lifting only the low lines still lies inside the ordinary reserve.
    shifted = np.where(abs(spec.energy) < 1, lifted.energy, spec.energy)
    low = replace(spec, energy=shifted)
    np.testing.assert_allclose(contact.echoes(low, "sea", .5),
                               contact.echoes(spec, "sea", .5), atol=1e-13, rtol=0)
    assert contact.work(low, "sea")[0][38] == 0


@pytest.fixture(scope="module")
def panels():
    return json.loads(json.dumps(run(raw=True), default=encode, allow_nan=False))


def test_held_echoes_and_nontransfer_costs(panels):
    price = T*float(guide.modes(8)[2][0][0])
    for name, simulation in panels.items():
        reports = simulation["report"]
        if name == "scalar":
            assert all("reflection" in r["unresolved"] for r in reports.values())
            continue
        assert reports["agreement"]
        target = price*(.75 if name == "weaker" else 1.)
        splitting = 1. if name == "visitor" else .5
        for bank in ("L", "R"):
            panel = reports[bank]
            assert all(panel["held"]) and panel["control"]
            assert intersects(panel["rest"], (target, target))
            assert panel["rest"][1]-panel["rest"][0] < .035
            assert panel["refused_work"][0] > 60
            work = panel["work"]
            assert work["mean_pass"] and work["balance"]
            assert intersects(work["release"], (splitting, splitting))
            assert work["line_pass"] == ((name, bank) != ("weaker", "R"))
            if not work["line_pass"]:
                assert work["blocked"][0] > work["pair"][1]


def test_contamination_is_a_different_transition():
    s = contact.spectrum(bench.Array(coupling=.75), -1, 2)
    m = abs(s.energy[s.selected])
    # At weaker coupling the vacancy can change its pitch for almost
    # the price of an extra pair. Enumerate these changes independently.
    prices = s.energy[(s.energy > 0) & (s.tap > 0)]
    moves = np.rint(UNIT*(prices-m))
    assert np.any(moves == round(UNIT*2*m))
    # The original occupied-to-empty line itself is still blocked.
    full, empty = contact.populations(s, "loaded")
    assert full[s.selected] == 0 and empty[s.selected] > 0


def test_reader_rejects_malformed_and_spurious_records(panels):
    data = panels["common"]["rows"]["L"]
    taps = [np.array(data[k]["echo"]) for k in ("empty", "sea", "loaded")]
    with pytest.raises(Unresolved):
        read.weigh(taps[0], taps[1], taps[1])
    with pytest.raises(ValueError):
        read.fringe(taps[0].astype(float))
    taps[0][1, 1] = TRIALS+1
    with pytest.raises(ValueError):
        read.fringe(taps[0])
    with pytest.raises(ValueError):
        read.infer({**data, "loaded": {**data["loaded"], "refusals": []}})
    with pytest.raises(Unresolved):
        read.work({**data["sea"], "balance": [0, TRIALS, 0]})
