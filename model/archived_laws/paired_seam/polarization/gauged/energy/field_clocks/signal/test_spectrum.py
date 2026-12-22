"""Check a charged transfer against the full occupied determinants and direct evolution."""

from dataclasses import asdict, replace
import json

import numpy as np
import pytest
from scipy.linalg import expm

from ......wilson.geometry import load_sphere
from .....law import Law, hopping
from ....law import charges, prices
from ....timing.reader import overlap
from ...law import Repair
from ...order import WEAK
from ...settling.contact import polar
from ...settling.individual.experiment import TICK
from ...settling.phase import Train, send
from ...settling.words import FULL, STRENGTH, carrier
from .partners import book, comparison as partners, decide, endpoint
from .spectrum import DEPTH, TILT, comparison, read, release


@pytest.mark.parametrize("sign,repair", [(1, Repair()), (-1, Repair(branch="global"))])
def test_joint_reference_and_charged_arm(sign, repair):
    net = carrier(1)
    n = len(net.neighbours)
    final = (polar(sign, 3),)*n
    data = comparison(net, final, repair, verbose=True)
    t = hopping(load_sphere(1))
    matter = Law().matter(t, "weak", np.full(n, 3*sign))
    basis = np.vstack((np.eye(2*n), -sign*np.eye(2*n)))/np.sqrt(2.)
    g = np.eye(n)
    g[np.arange(n)[:, None], net.neighbours] = 1/3
    k = g-5*np.eye(n)/3
    for row in data["records"][::2]:
        a, via, b = row["links"]

        def energy(left=0., right=0., transfer=False, mate=0.):
            occupied = basis.copy()
            sites = np.arange(n).repeat(2)
            profile = np.zeros(n)
            if transfer:
                occupied[:, 2*a] = basis[:, 2*b]
                occupied[2*n:, 2*a] *= -1
                sites[2*a] = b
                profile[[a, via, b]] = prices()[charges(repair.branch)[3]]*np.array([.5, 1., .5])
            else:
                for x, angle in ((a, left), (b, right)):
                    occupied[:, 2*x] *= np.cos(angle)
                    partner = basis[:, 2*x].copy()
                    partner[2*n:] *= -1
                    occupied[:, 2*x] += np.sin(angle)*partner
            # Opposite Wilson diagonal for the second spin. Rephase its flipped basis.
            slot = 2*a+1
            partner = basis[:, slot].copy()
            partner[2*n:] *= -1
            occupied[:, slot] = np.cos(mate)*basis[:, slot]-np.sin(mate)*partner
            matrix = occupied.T @ (matter @ occupied)
            trace = np.bincount(sites, weights=matrix.diagonal().real, minlength=n)
            trace -= 3*(FULL-2*STRENGTH[6])
            exchange = (abs(matrix)**2*(1+g[sites[:, None], sites])/2).sum()
            square = trace @ g @ (trace+2*profile)-exchange+profile @ k @ profile
            return trace.sum()+profile.sum()-repair.coupling*square/2

        pair = energy(transfer=True)
        neutral, charged = endpoint(net, final, repair, a, TICK, True)
        for angle in (.3, np.pi/2, -np.pi/4):
            v = np.array([np.cos(angle), np.sin(angle)])
            price = TICK*(energy(transfer=True, mate=angle)-pair)
            assert abs(v @ charged @ v-price) < 1e-10
            for other in (0., -.4, np.pi/2):
                w = np.kron([np.cos(other), np.sin(other)], v)
                price = TICK*(energy(other, mate=angle)-energy())
                assert abs(w @ neutral @ w-price) < 1e-10
        reference = np.zeros((4, 4))
        for i in range(4):
            reference[i, i] = energy((i//2)*np.pi/2, (i%2)*np.pi/2)-pair
        for i, j in ((0, 1), (2, 3), (0, 2), (1, 3)):
            diagonal = (reference[i, i]+reference[j, j])/2
            mix = energy(((i//2)+(j//2))*np.pi/4, ((i%2)+(j%2))*np.pi/4)
            reference[i, j] = reference[j, i] = mix-pair-diagonal
        spin = [np.cos(TILT), -np.sin(TILT)]
        launch = np.kron(spin, spin)
        for power in (0, 5, DEPTH):
            z = launch @ expm(-1j*reference*TICK*(1 << power)) @ launch
            train = row["signs"]
            np.testing.assert_allclose(z, train.cosine[power]+1j*train.sine[power],
                                       rtol=0., atol=2e-8)


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_charged_spectrum_and_changed_clock(level):
    net = carrier(level)
    for repair, r in ((WEAK, 2), (Repair(), 3), (Repair(branch="global"), 3)):
        reference = None
        for tick, sign in ((TICK, 1), (.009, -1)):
            final = (polar(sign, r),)*len(net.neighbours)
            data = comparison(net, final, repair, tick=tick, verbose=True)
            json.dumps(data, default=asdict, allow_nan=False)
            band = data["envelope"]
            assert band["above_diagonal"] > .0029
            assert band["above_precession"] > .00017
            assert data["remainder"] < .016
            assert data["per_mean"] == 64596
            if reference is not None:
                overlap(reference, band["per_hand_radian"])
            reference = band["per_hand_radian"]
            for row in data["records"]:
                actual = row["signs"]
                noisy = Train(*(tuple(np.clip(np.array(v)+offset, -1., 1.)) for v, offset in
                                ((actual.cosine, -.02), (actual.sine, .02))))
                overlap(read(noisy), row["fit"])


def test_same_charge_alphabet_different_penalty_and_unresolved_lines():
    net = carrier(1)
    final = (polar(1, 3),)*len(net.neighbours)
    with pytest.raises(ValueError, match="Incompatible"):
        comparison(net, final, Repair(), square=.01)
    with pytest.raises(ValueError, match="resolve"):
        release(.2, (0., 1.), (1., 0.), TICK, len(final))
    a, b = (send(v, power=DEPTH) for v in (.235, .731))
    with pytest.raises(ValueError):
        read(replace(a, sine=a.sine[:-1]))
    with pytest.raises(ValueError):
        read(Train(*(tuple((np.array(u)+v)/2) for u, v in
                     ((a.cosine, b.cosine), (a.sine, b.sine)))))
    for v in (-1.6, 0., 1.7):
        line = read(send(v, power=DEPTH))
        assert line.low <= v <= line.high


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_blind_charge_decision_with_different_gears(level):
    net = carrier(level)
    for r, h in ((2, WEAK.coupling), (3, Repair().coupling)):
        for tick, sign in ((TICK, 1), (.009, -1)):
            final = (polar(sign, r),)*len(net.neighbours)
            settings = []
            for name in ("electric", "global"):
                row = partners(net, final, Repair(h, name), tick=tick, verbose=True)
                json.dumps(row, default=asdict, allow_nan=False)
                settings.append((row["ticks"], row["axis"], row["neutral"]))
                assert row["error_bound"] < .86
                assert row["decision"] == name
                assert min(map(abs, row["score"])) > .91
                signals = [complex(*z) for z in row["signs"]]
                axis = complex(*row["axis"])
                for phase in (1., 1j, np.exp(1j*.37)):
                    record = [z*phase for z in signals]
                    assert decide(record, axis, .021)[1] == name
                assert decide((0j, signals[1]), axis, .021)[1] is None
            assert settings[0] == settings[1]
    with pytest.raises(ValueError):
        book([])
