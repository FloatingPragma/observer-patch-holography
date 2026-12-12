"""Audit the closure, six signed exchanges, phase split and two independent inverses."""

from fractions import Fraction
from math import cos, pi, sin

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.electric import ElectricField, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_stagger as s

c = s.c


def test_retraced_charge_and_actual_slot_writes():
    # The return is an endpoint transposition with every relay left in place.
    for sign in (-1, 0, 1):
        for tag in s.TAGS:
            opening = s.field(sign, tag)
            assert all(opening[e] in (0, 3, 6, 9, 12) for e in c.contacts()[6:])
            assert s.price(sign, tag, 0)-s.price(sign, tag, 1) == (
                0 if tag == "upper" else Fraction(sign, 4))
            blank = [0]*11+[6]
            active = ([4, 5, 5]+[0]*9 if tag == "angular"
                      else [5 if tag == "lower" else 4]+blank[1:])
            for r in range(6):
                stocks = [list(blank) for _ in range(6)]
                stocks[r] = list(active)
                field = ElectricField(c.contacts(), s.field(sign, tag, r))

                def transact(j):
                    a, b = c.CYCLE[j]
                    for i in range(12 if tag == "angular" else 1):
                        x, y = stocks[j][i], stocks[j+1][i]
                        result = swap_term(x, y, field.read(a, b))
                        stocks[j][i], stocks[j+1][i] = result.left, result.right
                        field.apply_term(a, b, result)

                for j in (4, 3, 2, 1, 0, 1, 2, 3, 4):
                    transact(j)
                end = {0: 5, 5: 0}.get(r, r)
                assert stocks == [active if k == end else blank for k in range(6)]
                assert {e: field.read(*e) for e in c.contacts()} == s.field(sign, tag, end)
                assert field.enclosed((c.RING[end],)) == (-3 if tag == "upper" else -6)

    # The unused direct seam would return the material with one extra winding.
    end = s.field(1, "angular", 5)
    end[c.CYCLE[5]] += 3
    assert all(end[e]-s.field(1, "angular", 0)[e] == 3 for e in c.CYCLE)


def test_same_charge_and_dark_node_without_periodic_shortcut():
    # Direct physical seam on the unwrapped line. The two outer terms
    # land at the same material site in distinct electric words.
    v = np.zeros(9)
    v[[2, 4, 6]] = np.array([1., -1., 1.])/np.sqrt(3)
    split = (np.roll(v, 1)+np.roll(v, -1))/2
    assert np.flatnonzero(split).tolist() == [1, 7]
    assert np.isclose(split@split, 1/6)
    for gain in (.5, 1.):
        b = v/8-gain*split
        assert np.isclose(b@b, 1/64+gain*gain/6)


def test_continuous_shell_and_exact_pulsed_dispersion():
    d = np.diag((-1.)**np.arange(6))
    identity = np.eye(6)
    for twist in (0, 1):
        t = s.translation(twist)
        a = (t+t.T)/2
        for sign in (-1, 0, 1):
            charges = np.diag([float(s.price(sign, "angular", j)) for j in range(6)])
            for gain, h in ((1., 1.), (.5, 1.), (1., .5)):
                independent = expm(-.5j*h*charges)
                generator = charges.copy()
                for step, first in enumerate((0, 1, 0)):
                    for j in range(first, 6, 2):
                        v = identity[j]-(-1)**(twist*(j == 5))*identity[(j+1) % 6]
                        k = np.outer(v, v)/2
                        if step < 2:
                            generator += gain*k
                        independent = expm(-1j*gain*h*k/(1 if first else 2))@independent
                independent = expm(-.5j*h*charges)@independent
                measured = s.word(sign, "angular", twist, gain, h)
                np.testing.assert_allclose(measured, independent, atol=1e-14)
                mid = np.trace(generator)/6
                b = generator-mid*identity
                np.testing.assert_allclose(b, sign*d/8-gain*a, atol=1e-14)
                np.testing.assert_allclose(b@b, identity*(sign/8)**2+gain*gain*a@a, atol=1e-14)
                for k in range(twist, 6, 2):
                    p = k*pi/6
                    mode = np.exp(1j*p*np.arange(6))/np.sqrt(6)
                    block = np.column_stack((mode, d@mode))
                    split = block.conj().T@measured@block*np.exp(1j*h*mid)
                    expected = cos(h*sign/8)*(1-2*sin(gain*h/2)**2*cos(p)**2)
                    assert abs(np.linalg.det(split)-1) < 1e-13
                    assert abs(np.trace(split)/2-expected) < 1e-13


def test_inverse_blind_to_scale_and_staggering():
    # Synthesize unrelated amplitudes and signs, including p on either
    # side of the maximum of 4p(1-p).
    for angle in (.03, .17, .49, .71):
        for p in (.03, .43, .5, .76):
            q = 4*p*(1-p)*cos(angle)**2
            x = s.transfer_inverse(s.c.interval(p, .001), s.c.interval(q, .001))
            result = s.energy(x, [1., 1.])
            assert result[0] < angle < result[1]
    assert s.squared_sine([1., 4.]) == [0, 1]


def test_counts_withheld_modes_and_controlled_signs():
    data = s.run()
    assert data["work"]["total"][0] > .019
    assert data["work"]["electric"][1] < -.054
    assert data["standard"]["field_prices"] == ["19/4", "5", "19/4"]
    assert data["reversed"]["field_prices"] == ["31/4", "9", "37/4"]
    assert data["flat"]["field_prices"] == ["33/8", "39/8", "39/8"]
    assert data["single"]["acceptance"] == data["neutral"]["acceptance"] == 1/6
    for name in ("standard", "half_gain", "half_dwell", "flat", "reversed", "single", "neutral"):
        result = data[name]
        expected = 0 if name in ("flat", "neutral") else -.125 if name == "reversed" else .125
        assert result["mass"][0] <= abs(expected) <= result["mass"][1]
        assert result["signed"][0] <= expected <= result["signed"][1]
        if expected:
            assert result["mass"][0] > .11
        else:
            assert result["mass"][1] < .01
        for mode, bank in result["modes"].items():
            for j in (0, 5):
                for b, value in zip(bank[f"phase_{j}"],
                                    (cos(mode*pi/3), sin(mode*pi/3)), strict=True):
                    assert b["interval"][0] <= value <= b["interval"][1]
            for a, b in ((bank["forecast"]["energy"], bank["measured"]),
                         (bank["forecast"]["arrival"], bank[5]["interval"])):
                assert max(a[0], b[0]) <= min(a[1], b[1])
            for step in (1, 2, 5):
                assert bank[step]["failures"]+bank[step]["hits"] <= data["attempts"]
        for pair in result["directional"]:
            a, b = pair["forecast"], pair["observed"]["interval"]
            assert max(a[0], b[0]) <= min(a[1], b[1])
    a, b = data["standard"]["directional"]
    assert a["observed"]["interval"][0] > .19 and b["observed"]["interval"][1] < .05
    assert data["reversed"]["directional"][0]["observed"]["interval"][1] < .05
