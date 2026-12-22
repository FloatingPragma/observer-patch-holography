"""Check identifiability, a charge reference error and a false quadratic law."""

import numpy as np
import pytest

from ...law import Repair
from ...order import WEAK
from ..contact import polar
from ..phase import predicted, send
from ..test_occupation import projected_cost
from ..words import carrier
from .design import I, J, SIGNED, design, monomials
from .experiment import TICK, emission, report, shares
from .reader import POWER, bookings, read, solve, unfiltered


def test_rank_and_two_invisible_coefficients():
    d = design()
    rows = monomials(d.after)-monomials(d.before)
    assert np.array_equal(d.numerator @ rows, d.denominator*np.eye(210, dtype=int))
    assert np.all(d.before.sum(axis=1) % 2 == 0)
    assert np.all(d.after.sum(axis=1) % 2 == 0)
    assert np.all((d.after-d.before) @ SIGNED % 13 == 0)
    q = np.r_[SIGNED, np.zeros(len(I), dtype=int)]
    square = np.r_[SIGNED**2, 2*SIGNED[I]*SIGNED[J]]
    blind = rows @ np.stack((q, square), axis=1)
    assert not blind[:208].any()
    assert np.array_equal(blind[208:], [[13, 91], [-13, 91]])
    assert len(bookings()) == 234


def test_unsupplied_coefficients_and_nonquadratic_control():
    rng = np.random.default_rng(9456)
    d = design()
    coefficients = rng.uniform(-.015, .015, 210)
    difference = monomials(d.after)-monomials(d.before)
    raw = difference @ coefficients
    field = rng.uniform(-.1, .1, 210)*(d.before @ SIGNED != 0)
    trains = {key: send(raw[i]+(1+2*turn)*field[i], power=POWER)
              for key in bookings() for i, turn in [key]}
    cost = read(trains)
    assert np.all(abs(cost.coefficients-coefficients) <= cost.uncertainty)
    # A seventh-order term vanishes on the whole training set.
    assert max(d.after.sum(axis=1)) == 6
    all_flipped = np.ones((1, 20), dtype=int)
    hidden, = cost.predict(all_flipped)
    assert hidden.low <= coefficients.sum() <= hidden.high
    assert coefficients.sum()+.01 > hidden.high
    del trains[209, 1]
    with pytest.raises(ValueError):
        read(trains)


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_scale_and_reversed_counter(level):
    net = carrier(level)
    for rule, r in ((Repair(), 3), (WEAK, 2), (Repair(branch="global"), 3), (Repair(0.), 2)):
        final = (polar(-1, r),)*len(net.neighbours)
        out = report(net, final, rule, verbose=True)
        assert out["held_out_neutral"] == 31
        assert out["integer_changes"] == [208, 209]
        assert max(x.high-x.low for x in out["single_costs"]) < 7e-6
        assert max(x.high-x.low for x in out["unfiltered_single_costs"]) < 5e-9
        lost, added = [out["single_costs"][j] for j in (6, 16)]
        if rule.coupling:
            assert lost.high < added.low
        else:
            assert lost.low <= .15 <= added.high
        profile = shares(net, rule)
        for q in (-3, 3):
            assert abs(profile[q, 1]-3*profile[q, 0]) < 1e-12


def test_energy_shift_is_seen_only_by_the_cyclic_comparisons():
    net = carrier(1)
    final = (polar(1, 3),)*len(net.neighbours)
    base = emission(net, final, Repair())
    altered = emission(net, final, Repair(), linear=.25, square=.01)
    assert {i for i, k in base if abs(base[i, k]-altered[i, k]) > 1e-10} == {208, 209}

    def fit(data):
        return read({key: send(v, power=POWER) for key, v in data.items()})

    delta = fit(altered).coefficients[:20]-fit(base).coefficients[:20]
    assert np.max(abs(delta-TICK*(.25*SIGNED+.01*SIGNED**2))) < 1e-12
    # An uncalibrated reference carrying the opposite integer charge is a tie.
    d = design()
    compensation = -.25*TICK*((d.after-d.before) @ SIGNED)
    linear = emission(net, final, Repair(), linear=.25)
    assert max(abs(linear[i, k]+compensation[i]-base[i, k]) for i, k in base) < 1e-13


def test_against_full_projected_occupations_and_direct_reader():
    net = carrier(1)
    n = len(net.neighbours)
    a = int(net.neighbours[0, 0])
    final = (polar(1, 3),)*n
    data = emission(net, final, Repair())
    angular = solve({key: predicted(v, power=POWER) for key, v in data.items()})
    steps = 2500*n
    # Diagonal sines check the short reader. They are not unfiltered data.
    direct = unfiltered({key: np.sin(np.arange(1, 11)*v/steps) for key, v in data.items()}, steps)
    cost = projected_cost(net, Repair())
    ordinary = np.zeros((n, 10, 2))
    ordinary[:, :, 0] = 1
    d = design()
    words = np.vstack((np.eye(20, dtype=int), d.before[-2:], d.after[-2:],
                       np.ones((1, 20), dtype=int)))
    baseline = cost(ordinary)
    for x, bound, short in zip(words, angular.predict(words), direct.predict(words), strict=True):
        w = ordinary.copy()
        w[a, :, 0] -= x[:10]
        w[a, :, 1] += x[10:]
        expected = TICK*(cost(w)-baseline)
        assert bound.low <= expected <= bound.high
        assert short.low <= expected <= short.high
