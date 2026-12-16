"""Challenge the comparison with phase aliases, weak probes and moved prices."""

from math import hypot, pi

import numpy as np
import pytest
from flint import arb, ctx
from scipy.linalg import expm

from . import crossing, ratio


def real_records(g, chi, angle):
    kick = expm(-1j*np.array([[4*chi, -g], [-g, -4*chi]]))
    period = kick @ np.diag(np.exp([1j*angle, -1j*angle]))
    vectors = np.array([[1/np.sqrt(2), 1.], [1/np.sqrt(2), 0.]])
    return np.array([abs((u @ vectors)[0])**2 for u in (period, period @ period)])


@pytest.mark.parametrize("scale", [1., 1.25, -1., 5.])
def test_unwrap_unnecessary(scale):
    g, chi, phase = pi/4, scale/108, .37
    w = hypot(g, 4*chi)
    rows = real_records(g, chi, phase)
    alias = pi/w-1
    np.testing.assert_allclose(rows, real_records(g*alias, chi*alias, -phase),
                               rtol=0, atol=1e-14)
    with ctx.workprec(160):
        for factor in (1., alias, 2*pi/w+1, 4.7):
            observed = real_records(factor*g, factor*chi, phase*factor)
            value = ratio.ratio(observed, 1e-13)
            assert abs(value-chi/g) < 1e-9


def test_reject_invisible_and_reversed():
    with pytest.raises(ValueError):
        ratio.ratio([[.5, 1.], [.5, .5]], .00001)
    with pytest.raises(ValueError):
        ratio.orientation(np.zeros((2, 2)))
    with pytest.raises(ValueError):
        ratio.compare(arb(.01), arb(1.), [arb(-.03)])


def test_direction_when_both_phases_rescale():
    with ctx.workprec(160):
        rng = np.random.default_rng(2026120202)
        for t in (.37, .98, 1.78):
            raw = crossing.signal(0, np.array([.025, .001])*t)
            hits = crossing.draw(rng, raw[:2].imag)
            assert ratio.orientation(hits).contains(arb("0.04"))


def test_registered_contacts_and_all_six_windows():
    values = ratio.run()["readings"]
    assert set(values) == {"1597151118", "1597151106"}
    for record in values.values():
        for key in ("even", "odd"):
            channel = record[key]
            lo, hi = channel["contact"]
            assert lo < 1/(27*pi) < hi
            assert len(channel["comparisons"]) == 3
            for face in channel["comparisons"]:
                a, b = face["relative"]
                assert -.0161 < a < 0 < b < .0083
                r, s = face["rest"]
                assert r < channel["rest"][1] and s > channel["rest"][0]
                lower, upper = face["direction"]
                assert lower > 0
                assert upper < 1.25*channel["direction"][0]
