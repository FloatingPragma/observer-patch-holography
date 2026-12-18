"""Check home-local availability, threshold behaviour and the path bounds."""
from itertools import product
import json
from math import sqrt

import numpy as np
from numpy.polynomial.hermite_e import hermegauss
import pytest

from ..unison import observer
from . import tick


def test_threshold_equality_bounded_steps_and_order():
    sums = np.array([1., 100., -10., -10., 100.])
    assert tick.counter(sums).tolist() == [1, 2, 2, 2, 3]
    assert tick.measure([0., 0.]) == -1.5
    # Same final mean, different count because a missed tick cannot be caught up.
    first = np.r_[np.zeros(50), np.ones(50)]
    assert tick.counter(first.cumsum())[-1] == 50
    assert tick.counter(first[::-1].cumsum())[-1] == 70
    for rate in [0., .25, .5, .75, 1.]:
        k = np.arange(1, 500)
        np.testing.assert_array_equal(tick.counter(k*rate**2), np.floor(k*rate))


def test_envelope_monotonicity():
    cumulative = np.array([.25, 1., 1., 2., 2.])
    lower, upper = tick.counter(cumulative-.5), tick.counter(cumulative+.5)
    for delta in product((-.5, 0., .5), repeat=len(cumulative)):
        path = tick.counter(cumulative+delta)
        assert np.all((lower <= path) & (path <= upper))
        assert np.isin(np.diff(path, prepend=0), [0, 1]).all()


def test_moment_bound_from_both_quadratures():
    x, p = hermegauss(48)
    weights = np.outer(p, p)/(2*np.pi)
    noise = np.sqrt(3)*(x[:, None]+1j*x[None, :])
    for m in (0., .25, 1.):
        b = 2*sqrt(m)*np.exp(1j*.71)+noise
        q = tick.measure(np.stack([b.real, b.imag], axis=-1))
        assert np.sum(weights*q) == pytest.approx(m, abs=1e-12)
        v = 2.25+3*m
        assert np.sum(weights*(q-m)**2) == pytest.approx(v)
        for d in (-.22, -.09, .09, .22):
            log_mgf = np.log(np.sum(weights*np.exp(d*(q-m))))
            exact = -np.log1p(-1.5*d)-1.5*d+1.5*m*d*d/(1-1.5*d)
            assert log_mgf == pytest.approx(exact, abs=1.e-12)
            assert log_mgf < .5*d*d*v/(1-1.5*abs(d))


def test_every_local_counter_from_home_zero_packet():
    data = json.loads((tick.HERE/"tick.json").read_text())
    for key, row in data["local"].items():
        folder = tick.HERE/"records"/key
        log = json.loads((folder/"home.json").read_text())
        with np.load(folder/"pass.npz") as tape, np.load(folder/"versions.npz") as book:
            home = next(observer.packets(log, tape, book))
        assert row["home"] == home["home"] == 0
        slot = home["face"].index(row["corner"])
        total, ticks = 0., []
        for k, pair in enumerate(home["rate"][:, slot, 2:], 1):
            total += abs(complex(*pair)/2)**2-1.5
            if sqrt(k*max(0., total)) >= len(ticks)+1:
                ticks.append(k)
        assert row["tick_writes"] == ticks
        assert row["ticks"] == len(ticks)


def test_archived_scores_and_short_windows():
    output = tick.run()
    saved = json.loads((tick.HERE/"tick.json").read_text())
    assert output["omit"] == "L2-6093"
    assert set(output["local"]) == set(saved["local"])
    def compare(row, ref):
        assert row["count"] == ref["count"] and row["n"] == ref["n"]
        assert row["total"] == pytest.approx(ref["total"])
        for name in ("reference", "squared", "unit", "zero"):
            assert row[name] == pytest.approx(ref[name], abs=1.e-8, rel=1.e-10)
    for key, row in output["local"].items():
        compare(row["window"], saved["local"][key]["window"])
        assert row["tick_writes"] == saved["local"][key]["tick_writes"]
        assert row["active_sha256"] == saved["local"][key]["active_sha256"]
        for name in ("reference", "unit", "squared", "zero"):
            limits = row["window"][name]
            assert limits["low"] == 0 and limits["high"] == row["window"]["n"]
    for key in ("L1", "L2", "shorter"):
        compare(output[key], saved[key])
        band = output[key]["reference"]
        assert band["low"] <= output[key]["count"] <= band["high"]
