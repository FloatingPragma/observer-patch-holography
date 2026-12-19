"""Cross-check repeated decisions, geometry, receiver timing and noise."""
from itertools import product

import numpy as np
import pytest

from ..chime import sphere
from ..unison.candidate import appointments
from ..unison_loom.test_late_signal import visit
from . import repeated as r


@pytest.mark.parametrize("key", r.PAIRS)
def test_four_decisions(key):
    info, tape, _ = r.cf.delivery(key)
    pair, mesh = r.PAIRS[key], r.reader.layout(info)
    book = r.alternatives(info, mesh, tape["lo"]-tape["hi"], pair)
    bits = np.tile(tape["lo"][:r.clock.STOP] > tape["hi"][:r.clock.STOP], (16, 1, 1))
    for j, (e, k) in enumerate((e, k) for e, a, b in pair for k in (a, b)):
        bits[:, k-1, e] ^= (np.arange(16) >> j) % 2 != 0
    visits, pairs, index, _, _ = appointments(info)
    for reverse in (False, True):
        layers = sphere._layers(pairs, visits, reverse)
        loads = np.tile(info["initial_loads"], (16, 1)).astype(int)
        for t in range(bits.shape[1]):
            np.testing.assert_array_equal(visit(layers, index, loads, bits[:, t]), book[:, t])
            flags = (loads == 0).any(axis=1).astype(int)+2*(loads == 2).any(axis=1)
            assert np.all(flags == info["stop_flags"][t+1])
        assert np.all(loads == loads[0])

    # Distances from incident corners by growing through the home lists.
    times, lead = r.stations(info, pair)
    for i, (e, a, b) in enumerate(pair):
        x, y = mesh.pair[e]
        ends = set(info["faces"][x]).intersection(info["faces"][y])
        d = np.full(mesh.corners, mesh.corners)
        d[list(ends)] = 0
        for _ in range(mesh.corners):
            old = d.copy()
            for face in info["faces"]:
                d[face] = np.minimum(d[face], 1+min(d[face]))
            if np.array_equal(old, d):
                break
        np.testing.assert_array_equal(times[2*i], a+d)
        np.testing.assert_array_equal(times[2*i+1], b+d)

    # An explicit static embedding with arbitrary receiver epochs.
    # Both radii are lengthened equally, so every observed lag remains fixed.
    dates = np.array([s[1:] for s in pair]).ravel()
    a, _, b, _ = (times[:, lead != 0]-dates[:, None])+4
    x = (a*a-b*b+36)/12
    y = np.sqrt(a*a-x*x)
    np.testing.assert_allclose(np.hypot(x-6, y), b)
    # Alternatively, coincident points with a different processing time on each path.
    wait = times-dates[:, None]
    np.testing.assert_array_equal(wait[::2], wait[1::2])
    assert wait.min() >= 0


def test_response_controls():
    rng = np.random.default_rng(42)
    a, b, y = rng.normal(size=(3, 26, 6, 4))
    # A true delay with a free gain beats the ordinary clock.
    pulse = (a-b)/2
    shifted = (a+b)/2
    shifted[2:] -= 3*pulse[:-2]
    assert r.shifted(shifted, a, b) < 0 < r.shifted(a, a, b)
    lead = np.array([2, -2, 4, -3, 2, 3])
    pair = ((0, 2, 12), (1, 3, 13))
    # Recover the coefficient on each unique report, including overlaps.
    paths = [b, b, b, b]
    a[..., 0] += 5
    b[..., 0] += 5
    report = r.directional(y, a, paths, [1]*4, pair, lead)
    coeff = np.zeros_like(y)
    for i, t in enumerate((2, 12, 3, 13)):
        main, _ = r.spread.axes(a[t:], b[t:], 1)
        for j in range(len(main)):
            v = np.einsum("ij,ij->i", a[t+j], main[j])
            delta = v[lead > 0].mean()-v[lead < 0].mean()
            side = (1 if i < 2 else -1)
            for k, s in enumerate(np.sign(lead)):
                coeff[t+j, k] += main[j, k]*max(0., side*delta)*side*s/np.sum(s*lead > 0)
    assert report["observed"] == pytest.approx((coeff*y).sum()/np.sqrt(3*(coeff**2).sum()))
    with pytest.raises(ValueError, match="unresolved receiver contrast"):
        r.directional(y, np.ones_like(a), [np.ones_like(a)]*4, [1]*4, pair, lead)


def test_unequal_clocks():
    pair = r.PAIRS["L2-7093"]
    # Independent constant detector waits and arbitrary launch dates in
    # static optical coordinates. Recover identical arrival intervals.
    launches = np.array([3., 27., 12., 34.])
    periods = np.array([1., 1.03])
    paths = np.array([[7., 13.], [14., 6.]])
    offsets = np.array([11., -25.])
    waits = np.array([90., 170.])
    times = (launches[:, None]+paths.repeat(2, axis=0)+waits-offsets)/periods
    gaps = times[1::2]-times[::2]
    assert np.max(abs(gaps-np.array([[24], [22]]))) < 1
    bound = r.limits(pair, [4, -6], 1)
    assert max(periods)/min(periods) < bound["ratio"]
    assert np.log(25/23)+np.log(23/21) < bound["rate"]
    assert (times[2, 0]-times[0, 0])*periods[0] == pytest.approx(16)
    np.testing.assert_allclose(gaps*periods, [[24., 24.], [22., 22.]])


def test_interval_bounds():
    pair = r.PAIRS["L2-9093"]
    assert r.limits(pair, [2, -1], 1) is None
    with pytest.raises(ValueError):
        r.limits(pair, [2, -7], 10)
    # A separate numerical integration of conformal speed. Test endpoint
    # perturbations and both directions of rate change.
    grid, weights = np.polynomial.legendre.leggauss(32)
    for sign in (-1, 1):
        for rate in (.001, .1, .6):
            def interval(t, u):
                return np.exp(-sign*rate*((u-t)*grid+u+t)/2)@weights*(u-t)/2
            for delta in np.array(list(product((-.5, .5), repeat=4))):
                a, b, c, d = [2, 12, 6, 17]+delta
                ratio = interval(a, b)/interval(c, d)
                if sign > 0:
                    assert ratio >= np.exp(3*rate)*9/12-1.e-10
                else:
                    assert ratio <= np.exp(-3*rate)*11/10+1.e-10


@pytest.mark.parametrize("key,meters,pull,signs,charges", [
    ("L2-6093", 29, None, 0, 0),
    ("L2-7093", 43, 2.61888, 769, 284),
    ("L2-8093", 31, 3.37185, 657, 244),
    ("L2-9093", 65, 6.48372, 1088, 402),
])
def test_recorded_comparisons(key, meters, pull, signs, charges):
    panel = r.panel(key)
    field = panel["field"]
    assert len(set(field["meters"])) == meters
    for d in field["decisions"]:
        assert d["max_sd"] < .024
        assert abs(d["onset"]) < .06
    if pull is None:
        assert field["directional"] is panel["narrow"] is panel["wide"] is None
        assert field["decisions"][-1]["gain"] < 0
        return
    assert field["directional"]["observed"] == pytest.approx(pull, abs=.0001)
    assert abs(field["directional"]["transverse"]) < 2
    narrow = panel["narrow"]
    assert narrow["all"]["signs"] == signs
    assert narrow["charged"]["signs"] == charges
    assert narrow["all"]["comoving"] > 92
    assert narrow["charged"]["comoving"] > 29
    if key == "L2-9093":
        assert field["directional"]["dates"][1] < 1.24
        assert all(d["shifted"] > 2 for d in field["decisions"])
        assert min(narrow["charged"]["static"]) > 10
        assert panel["wide"]["charged"]["comoving"] > 16
        assert min(panel["wide"]["charged"]["static"]) < 1.08
    if key == "L2-8093":
        assert panel["wide"] is None
        assert field["decisions"][1]["shifted"] < 0
