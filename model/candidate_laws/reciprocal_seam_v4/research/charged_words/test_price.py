"""Frequencies from arrival copies, native work and motion under a separate law."""

from itertools import product
from math import hypot, pi

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import RATE
from ..internal_charge.balance import clock as neutral_counts
from ..paired_contacts.response import predict
from ..paired_contacts.release import I, X, Y, Z
from . import clock, echo, motion, scale, words
from .source import Source

D = hypot(1/24, RATE)-RATE


def contains(interval, target):
    assert interval[0] <= target <= interval[1]


def test_two_frequencies_without_entering_a_gain_or_mass():
    for stock, h in ((4, 0), (1, 1/216), (5, 1/24)):
        r = clock.sample(stock)
        for k in ("ideal", "sampled"):
            contains(r[k]["neutral"], RATE)
            contains(r[k]["charged"], hypot(h, RATE))
            contains(r[k]["difference"], hypot(h, RATE)-RATE)
        if stock != 4:
            assert r["sampled"]["difference"][0] > 0
    bounds = np.repeat(np.array(r["rates"])[:, :, None], 2, axis=2)
    with pytest.raises(ValueError):
        clock.read(np.zeros_like(bounds))
    bounds[-1, -1] = 1
    with pytest.raises(ValueError):
        clock.read(np.clip(bounds+[-1e-10, 1e-10], 0, 1))
    # Changing the incoming electric field changes the price with the same cut.
    assert np.linalg.norm(clock.arrivals(clock.edge(5, 1))-r["rates"][1]) > .1
    assert np.max(abs(np.array(neutral_counts())[:, 0]-[0, .5, 1, .5, 0])) < 1e-12


def test_electric_intercept_and_a_different_charge_with_the_same_fringes():
    results = clock.controls()
    report = results["prediction"]
    contains(report["intercept"], 0.)
    assert max(map(abs, report["intercept"])) < 2e-6
    assert report["ordinary"][0] > 8*report["near"][1] > 0
    observed = results["check"]["sampled"]["difference"]
    assert report["held_out"][0] < observed[0] < observed[1] < report["held_out"][1]
    lower, colour = clock.edge(), clock.edge(1, 4)
    assert lower.exterior != colour.exterior
    assert np.linalg.norm(colour.hamiltonian-lower.hamiltonian-I*16/108) < 1e-12
    assert np.max(abs(clock.arrivals(lower)-clock.arrivals(colour))) < 1e-10
    for f in (-1, 0, 1):
        x, y = clock.edge(5, f), clock.edge(5, 3-f)
        assert np.linalg.norm(x.hamiltonian-X @ y.hamiltonian @ X) < 1e-12


def test_preparation_width_and_native_charged_work():
    r = scale.scale()
    contains(r["sampled"]["observed"], r["mean"])
    contains(r["sampled"]["stationary"], D)
    contains(r["tilt"], 1/(24*RATE))
    assert 0 < r["sampled"]["stationary"][0] and r["sampled"]["width"] < D/4
    assert r["raw"][0] < -.04 and r["raw"][1] > .04
    assert r["cut"] == -3 and r["leakage"] < 2e-7
    s = clock.edge()
    v = np.array(r["input"])
    for n in clock.STOPS:
        assert 1-abs(v @ s.evolve(n, v))**2 < r["leakage"]
    clean = scale.direction(scale.tilt(scale.rates(s.evolve(1))))
    assert np.linalg.norm(s.hamiltonian @ clean-(1/24+2*RATE+D)*clean) < 1e-12
    with pytest.raises(ValueError):
        scale.error_bound([(0., 1.), (.2, .4)], .1)


def test_one_charge_against_a_closed_store():
    for start in range(2):
        price = echo.price_cycle(Source(), start)
        assert abs(price[:, 0].mean()-17/24) < 1e-12
        assert np.allclose(price[:, 1], (-1)**start*np.array([-1/12, 1/12]))
    r = echo.sample()
    v = words.group().inputs(-1)[:, 1]
    assert np.max(abs(echo.tables(v, start=1)-r["rates"])) < 1e-10
    for name in ("ideal", "sampled"):
        contains(r[name], D)
        assert r[name][0] > .0011
    for opts in (dict(mark=True), dict(shuttle=False)):
        with pytest.raises(ValueError):
            echo.read(echo.tables(v, **opts), 1e-10)
    with pytest.raises(ValueError, match="spatial"):
        echo.read(echo.tables(np.eye(120)[:, 0]), 1e-10)


def test_native_two_contact_unitary_and_an_arbitrary_spin_reference():
    h = motion.isolated()
    charged, upper = clock.edge(), clock.edge(4)
    for n in (1, 2, 13):
        def unitary(s):
            return np.column_stack([s.evolve(n, x) for x in I])

        x = np.exp(-1j*n*8/12)*np.kron(unitary(charged), unitary(upper))
        assert np.linalg.norm(x-expm(-1j*n*h)) < 1e-12
    # At rest even the full moving comparison agrees on all four placement inputs.
    rest = motion.price([0., 0., 0.])
    for sign in (-1, 1):
        v = np.kron(np.eye(4), motion.align(sign))
        other = h+(motion.centre()-np.trace(h)/4)*np.eye(4)
        assert np.linalg.norm(rest @ v-v @ np.kron(other, I)) < 1e-11


def test_every_pitch_and_the_lowest_unused_input():
    c = motion.centre()
    choices = [(heavy, motion.slots(sign, heavy)) for heavy in (False, True) for sign in (-1, 1)]
    for p in product(pi*np.arange(4)/2, repeat=3):
        h = motion.price(p)
        assert np.linalg.norm((h-h.getH()).data) < 1e-11
        for heavy, v in choices:
            theta = np.array(p)*(-1 if heavy else 1)
            off = sum(s*a for s, a in zip(np.sin(theta), (X, Y, Z), strict=True))
            block = -RATE*((3-np.cos(theta).sum())*I-1j*off)
            d = D+2*RATE*heavy
            target = np.block([[d*I, block], [block.conj().T, -d*I]])
            assert np.linalg.norm(h @ v-v @ (target+c*np.eye(4))) < 1e-11
    gap = RATE*(-3-words.LOW)
    floor = gap-hypot(2*RATE+D, 6*RATE)
    assert floor > .30 > D
    h = motion.price([pi]*3)
    values = np.linalg.eigvalsh(h.toarray())-c
    assert abs(values[8]-floor) < 1e-11
    assert abs(np.linalg.eigvalsh(motion.price([0.]*3, reverse=True).toarray())[0]
               -np.linalg.eigvalsh(motion.price([0.]*3).toarray())[0]) > 1


def test_spin_pulse_prediction_on_both_copies_and_both_pairs():
    for s, heavy in product((-1, 1), (False, True)):
        expected = predict(D+2*RATE*heavy, RATE, heavy, pi/4)
        assert np.max(abs(motion.response(s, heavy=heavy)-expected)) < 1e-10
        scalar = motion.response(s, heavy=heavy, polar=False)
        assert np.max(abs(scalar[:, 0]-scalar[:, 1])) < 1e-10
        assert np.max(abs(scalar-expected)) > .2
