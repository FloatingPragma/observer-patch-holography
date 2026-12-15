"""Check forecasts on the full two links and variations that separate them."""

from fractions import Fraction

import numpy as np
import pytest

from . import contact, propagation, readout as q, screen, trials


@pytest.fixture(scope="module")
def bank():
    return q.experiment()


@pytest.fixture(scope="module")
def waves(bank):
    return q.instrument(bank[0], bank[2])


def test_scalar_filters_and_zero_mode():
    lam = np.r_[0., 1/400, np.linspace(.003, 4/3, 83)]
    t = 1-lam/2
    theta = np.arccos(t)
    stops = np.arange(q.WINDOW+1)
    x = np.cos((stops[:, None]+.5)*theta)/np.cos(theta/2)
    flat = np.where(lam > 0, 2., 0.)
    line = np.sqrt(lam/(1-lam/4))
    target = np.stack((flat, line, (line+lam)/2))
    for lag in (0, 2, 3):
        required = (target*np.cos(lag*theta))[:, None, :]*np.stack((np.ones_like(t), t*t))
        assert np.all(abs(q.filters(lag) @ x-required) <= q.errors(lag)[:, None, None])
    with pytest.raises(ValueError):
        q.forecast(np.zeros((q.WINDOW, 2)))
    with pytest.raises(ValueError):
        q.filters(q.WINDOW)


def test_one_normal_axis_and_equivalent_memory(bank, waves):
    chart, _, readers, returns = bank
    flat, line, two, walls = screen.kernels(chart, readers)
    forecast = q.forecast(returns)
    np.testing.assert_allclose(forecast[:, :2], np.stack((flat, line), axis=1),
                               rtol=0, atol=1e-10)
    np.testing.assert_allclose(walls, line, rtol=0, atol=1e-9)
    vacuum = 4*contact.CHI*(waves[0]**2).sum(axis=-1)
    assert np.all(abs(vacuum-line) <= q.errors()[1])
    ratios = forecast[..., 1]/forecast[..., 0]
    assert np.min(ratios[:, 0]-ratios[:, 1]) > .033
    assert np.min(ratios[:, 1]-ratios[:, 2]) > .006
    assert np.all(two[:, 1]/two[:, 0] < ratios[:, 2])


def test_closed_excursion_differs_from_paid_work(bank, waves):
    chart, d, readers, returns = bank
    bill, excess, mean = contact.deposits(chart, readers, d)
    observed = contact.observed(waves[0][:, 0], waves[1], mean)
    np.testing.assert_allclose(observed, contact.predicted(returns, mean),
                               rtol=0, atol=1e-10)
    np.testing.assert_allclose(bill[:, 0], bill[:, 1], rtol=0, atol=1e-13)
    assert np.min(bill) > .006
    np.testing.assert_allclose(2*excess/(contact.CHI*contact.J**2),
                               q.forecast(returns)[:, 0], rtol=0, atol=1e-7)
    ratio = np.log(abs(observed[:, 1]))/(4*np.log(abs(observed[:, 0])))
    variance = (waves[0]**2).sum(axis=-1)
    np.testing.assert_allclose(ratio, variance[:, 1]/variance[:, 0], rtol=0, atol=1e-12)
    out = trials.simulate(returns, *waves, mean)
    flat, line, upper = np.asarray(out["projected"]).transpose(1, 0, 2)
    lo, hi = np.asarray(out["charge"]).T
    assert np.all((upper[:, 1] < lo) & (hi < flat[:, 0]))
    assert np.all((line[:, 0] < hi) & (lo < line[:, 1]))


def test_occupation_and_shear_controls(bank, waves):
    forecast = q.forecast(bank[3])[:, 1]
    hot, fast = screen.changes(*waves)
    assert np.min(forecast[:, 1]/forecast[:, 0]-hot[:, 1]/hot[:, 0]) > .01
    scale = np.sqrt(5)/2
    changed = q.experiment(q.sf.H*scale)[3]
    assert np.max(abs(changed[1]-bank[3][1])) > .05
    predicted = q.forecast(changed)[:, 1]
    np.testing.assert_allclose(predicted, 4*contact.CHI*scale*fast, rtol=0, atol=1e-9)
    assert np.min(abs(forecast[:, 1]-predicted[:, 1])) > .01


def test_hidden_signal_costs_a_second_return(bank):
    chart, _, readers, returns = bank
    for edge in q.LINKS:
        row = chart.index[tuple(sorted(edge))]
        kick = {}
        for face, size in zip(chart.curl, chart.areas, strict=True):
            if row in face:
                for i, sign in face.items():
                    kick[i] = kick.get(i, 0)+Fraction(face[row]*sign, 9)/size
        assert kick[row] == Fraction(2, 9)
        assert sum(x*x for x in kick.values()) == Fraction(14, 81)
    out = propagation.compare(chart, readers, returns)
    assert out["first_error"] < 1e-14 and out["support"] == [11, 11]
    for key, target in (("free_second", 41/81), ("coupled_second", 19/36),
                        ("invisible_limit", 0), ("outside_square", 7/1296),
                        ("coupled_limit", 7/1296)):
        np.testing.assert_allclose(out[key], target, atol=1e-14, rtol=0)
    assert max(out["upper_at_one_per_mille"]) < .002
