"""Cross-check the drift, two-meter score, interpolation and three-home routes."""

from itertools import product
import json
from math import log, sqrt

import numpy as np
import pytest
from scipy.special import logsumexp

from ..chime import sphere
from ..unison.candidate import appointments
from . import clock_routes as routes, drift_clock as dc, reader
from .remote_trips import HERE, KEYS


def test_ordered_determinant_without_calibrating_the_fit():
    # A calculation on the law. This replay supplies no entries to the estimator.
    info, tape, signs, *_ = dc.packet("L2-7093")
    mesh = reader.layout(info)
    C = np.zeros((len(mesh.pair), mesh.corners))
    for ids, sides, reverse in mesh.rings:
        C[sides, ids[:, None]] = 1-2*reverse.astype(int)
    np.testing.assert_array_equal(C, dc.balance.loops(info, dc.balance.design(info)[0]))
    model = reader.replay(info, tape, signs, stop=12)
    r = model["electric"][:-1]@C
    b = model["loop"][:, :, 2]+1j*model["loop"][:, :, 3]
    change = b[1:]*np.conj(b[:-1])
    assert np.max(abs((change*np.exp(1j*r/6)).imag)) < 1.e-9
    assert np.linalg.norm((change*np.exp(-1j*r/6)).imag) > 10


def direct(data, x, y):
    """One angle at a time with an explicit time filter and scalar rotations."""
    trace, gain, close, opening = data
    values = []
    for c, selector in [(close, opening), (opening, close)]:
        smooth = np.pad(selector, ((2, 2), (0, 0)), mode="edge")
        m = sum(smooth[i:i+len(c)]*w for i, w in enumerate([1, 2, 3, 2, 1]))/9
        inputs = [m+.5*gain, np.diff(m, axis=0, prepend=np.zeros_like(m[:1]))+gain]
        phi = .5*(x*c+y*np.pad(c[:-1], ((1, 0), (0, 0))))
        signal = trace.real*np.sin(phi)+trace.imag*np.cos(phi)
        a, b = [dc.BET*np.sum(signal*w, axis=0) /
                np.sqrt(.5*np.sum(abs(trace*w)**2, axis=0)) for w in inputs]
        for s in (a, -a, -b, a-b):
            values.append(.5*np.log(2/(1+np.exp(-2*s))).sum())
    return np.array(values)


def test_grid_and_between_grid():
    data = dc.pairs("L1-6092")
    n = 12
    scores, curvature = dc.surface(data, n)
    lower = dc.lower_cells(scores, curvature)
    width = dc.TOP/n
    for i, j in product(range(n), repeat=2):
        at = direct(data, i*width, j*width)
        np.testing.assert_allclose(scores[:, i, j], at, atol=1.e-10)
        inside = direct(data, (i+.4)*width, (j+.73)*width)
        assert lower[i, j] <= logsumexp(inside)-log(8)


def test_reflection_and_shared_noise():
    # Unknown sign and height on every observation. An entire ring must
    # reflect together since consecutive products share a trace sample.
    x, y = .2, .17
    r = np.array([3., 1., -2., -4.])[:, None]
    heights = np.array([-1., .45, 0., 1.7, -1.2])[:, None]
    phase = np.vstack([[.4], .4+np.cumsum(x*r+y*dc.prior(r), axis=0)])
    noise = np.array([1+2j, -1j, .7, 2.3-.2j, -1.1j])[:, None]
    vals = []
    for side in (-1, 1):
        trace = (heights+noise.real+side*1j*noise.imag)*np.exp(-.5j*phase)
        a = dc.contrasts(trace[1:]*trace[:-1].conj(), 0., r)
        meter = r+side*np.array([1., -2., -.5, .8])[:, None]
        angle = .5*(x*meter+y*dc.prior(meter))
        vals.append((a*np.exp(1j*angle)).imag.sum(axis=1))
    np.testing.assert_allclose(vals[0], -vals[1], atol=1.e-12)
    # Two rings can depend perfectly on one seam error. Multiplying
    # their ordinary factors would yield an expectation above one.
    log_e = [dc.factors(np.array([[z, z]]))[0] for z in (-.6, .6)]
    assert np.exp(log_e).mean() == pytest.approx(1.)
    assert np.exp(2*np.array(log_e)).mean() > 1.2


@pytest.mark.parametrize("key", KEYS)
def test_four_routes_in_native_order(key):
    expected = routes.witness(key, reverse=True)
    assert expected == routes.witness(key)
    info, tape, *_ = dc.packet(key)
    w, homes, seams = routes.CASES[key]
    slots, pairs, ids, *_ = appointments(info)
    levels = sphere._layers(pairs, slots, False)
    codes = sphere._codes(info)
    start = info["initial_loads"] if w == 1 else codes[:, 3*w-4]//3 % 3
    for bits, readings in expected["outcomes"].items():
        votes = (tape["lo"][w-1] > tape["hi"][w-1]).astype(np.uint8)
        for bit, (s, _) in zip(bits, seams, strict=True):
            votes[s] = int(bit)
        trial = sphere._pass(np.array(start, dtype=np.uint8), levels, votes[ids])
        for j, (_, e) in enumerate(seams):
            listener = homes[j+1]
            i, k = pairs[list(ids).index(e)]
            peer = i if k == listener else k
            slot = slots[listener].index(peer)
            assert trial[listener, slot]//9 % 3 == readings[j]
    assert len(set(map(tuple, expected["outcomes"].values()))) == 3
    assert all(leg["extended_meets"] for leg in expected["legs"])


def test_two_band_upper_bound():
    # Diagonalize the delayed linear step rather than differentiating its trace.
    doc = json.loads((HERE/"drift_clock.json").read_bytes())["routes"]
    x, y = doc["bands"]
    for h in np.linspace(.18, .52, 16):
        for lag in np.linspace(0., 1., 9):
            def angle(k):
                g = h*k*k
                A = np.array([[1-h*(1-lag)*g, h], [-g, 1.]])
                assert np.linalg.det(A) == pytest.approx(1+lag*g*h)
                return abs(np.angle(np.linalg.eigvals(A)[0]))
            v = 4*sqrt((angle(y)**2-angle(x)**2)/doc["difference"])
            assert v <= routes.speed([x, y], doc["difference"], h)+1.e-10


def test_deliveries_and_bounds(monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("dynamical replay entered the clock")
    for fn in ("drift", "loops_and_gradient", "replay"):
        monkeypatch.setattr(reader, fn, forbidden)
    doc = json.loads((HERE/"drift_clock.json").read_bytes())
    result = dc.run()
    def compare(actual, expected):
        if isinstance(expected, dict):
            assert actual.keys() == expected.keys()
            for key, value in expected.items():
                compare(actual[key], value)
        elif isinstance(expected, list):
            assert len(actual) == len(expected)
            for x, y in zip(actual, expected, strict=True):
                compare(x, y)
        elif isinstance(expected, float):
            assert actual == pytest.approx(expected, abs=1.e-6)
        else:
            assert actual == expected
    compare(result, doc)
    assert result["L2"]["outer"]["half_or_more_lower"] > -log(dc.ERROR)
    assert result["shorter"]["outer"]["half_or_more_lower"] < -log(dc.ERROR)
    v = result["routes"]
    assert v["tests"]["L2"]["lag_allowed"] < v["required"] < v["tests"]["shorter"]["immediate"]
