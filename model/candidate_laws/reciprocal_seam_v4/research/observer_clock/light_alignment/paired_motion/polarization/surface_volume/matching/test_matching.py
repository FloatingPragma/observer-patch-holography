"""Check the pairing law, folded resolvent, charge experiment and controls."""

import numpy as np
import pytest

from .... import survey
from ...fixed_fork import fork
from .. import continuum
from .. import metric
from . import aperture, bands, detector, forecast, limit


@pytest.fixture(scope="module")
def pattern():
    return forecast.repeat.recover(survey.recover(), True)[0]


def test_finite_aperture_from_raw_signed_ends():
    # Independent reading of the signed terminal pairs and absolute columns.
    raw = survey.screen_inputs.read()
    names, marks = metric.joined(raw)
    data = survey.recover()
    np.testing.assert_array_equal(names, data.labels[data.terminals])
    special = names[:, 0] == 1597150939
    assert data.reports[special].tolist() == [20042]
    assert names[special, 1].tolist() == [1597150239]
    assert marks[special].tolist() == [[4, -7, 11]]
    for rows in aperture.run()["homes"].values():
        assert len(rows) == 29
        assert sum(r["matched"] for r in rows.values()) == 563
        assert sum(r["left"]+r["right"] for r in rows.values()) == 1177
        assert sum(r["slots"] for r in rows.values()) == 8956
        for h, row in rows.items():
            idx = marks[:, 0]-marks[0, 0] == h
            # Check every reported schedule on the actual joint support.
            counts = dict(row["payments"])
            weights = np.array([counts.get(number, 0) for number in data.reports[idx]])
            assert weights.sum() == 2*row["slots"] == sum(counts.values())
            for ends in names[idx].T:
                kinds, pos = np.unique(ends, return_inverse=True)
                freq = np.bincount(pos, weights=weights)
                assert abs(freq-weights.sum()//len(kinds)).sum() == 2*int(h == 3)
            if h == 3:
                assert (row["left"], row["right"], row["slots"]) == (22, 24, 264)
                assert counts[20042] == 23


def test_pairs_and_separation():
    for L in range(1, 21):
        n = L**3
        shift = bands.partner(L)
        assert np.gcd(1+L**2, n) == 1
        h = np.arange(n)
        assert np.array_equal(np.sort(((1+L**2)*h+L) % n), h)
        q = (h[1:, None]*shift) % n
        assert np.all(2*np.minimum(q, n-q).max(axis=1) >= L**2)
    with pytest.raises(ValueError):
        bands.partner(0)


def test_same_prices_on_trivalent_fork(pattern):
    links, g = fork.capacity(pattern.rate.sum())
    device = fork.Fork(links, None)
    a, b = detector.terminals(2, "matching")
    # Terminal and reference chains use the same two electric settings.
    for flags, delta, key in [(fork.FLAGS[:, :2], a, "terminal"),
                              (fork.FLAGS[:, 2:], b, "source")]:
        residual = device.parts[key]-flags @ delta
        assert np.ptp(residual) < 1e-14
    held = device.terms(g, 0.)["holding"]+np.diag(device.parts["trunk"])
    np.testing.assert_allclose(held, g*np.eye(6), rtol=0, atol=1e-13)
    for k in forecast.PITCHES.values():
        native = continuum.matrix(pattern, k)
        h = detector.operator(pattern, 1, k, "matching")
        np.testing.assert_allclose(h[2:, :2], native, rtol=0, atol=1e-13)


@pytest.mark.parametrize("flat", [False, True])
def test_schur_on_shifted_pitches(pattern, flat):
    m = detector.terminals(2, "matching")[0, 1]
    for L in (1, 2, 3, 4):
        for k in [np.zeros(3), *continuum.BEARINGS]:
            reduced = bands.read(pattern, L, k, m, flat)
            h = detector.operator(pattern, L, k, "flat" if flat else "matching")
            n = L**3
            # The imaginary parts of the two rails are kept. This also tests
            # the full residue matrix instead of just a frequency trace.
            e, u = np.linalg.eigh(h*n)
            assert np.count_nonzero(abs(e) < .09) == 4
            np.testing.assert_allclose(e, -e[::-1], atol=1e-11, rtol=0)
            for name, sl in [("positive", slice(2*n, 2*n+2)),
                             ("negative", slice(2*n-2, 2*n))]:
                read = reduced[name]
                np.testing.assert_allclose(e[sl], read["energy"], rtol=0, atol=1e-11)
                low = u[:, sl].reshape(2, n, 2, 2).sum(axis=1)/np.sqrt(n)
                np.testing.assert_allclose(np.sum(abs(low)**2)/2, read["retained"],
                                           rtol=0, atol=1e-11)
                a, b = low[:, 0]
                weights = [np.sum(abs(b)**2), np.sum(abs(a+b)**2)/2]
                np.testing.assert_allclose(weights, read["weight"], rtol=0, atol=1e-11)
            if not flat:
                assert max(reduced["tail"]) <= detector.tail_bound(pattern, L, k)+1e-13


def test_frozen_returns():
    result = detector.run()
    for readings in result["homes"].values():
        for name, tests in readings.items():
            value = tests["matching"]
            lo, hi = value["inferred"]
            assert lo < value["energy"] < hi
            assert hi-lo < 4e-6
            assert not lo <= tests["mean"]["energy"] <= hi
            assert np.max(value["error"]) < 3e-6
            assert np.min(value["margin"]) > 0
            for other in ("flat", "mean", "fixed"):
                assert np.max(tests[other]["margin"]) < 0
            centre = (np.array([[.289921, -.956506], [.151406, -.499519]])
                      if name == "rest" else
                      np.array([[-.194681, -.831571], [-.117640, -.502491]]))
            width = .00054 if name == "rest" else .00050
            for rule, row in tests.items():
                close = np.max(abs(row["measured"]-centre), axis=1) < width
                assert np.all(close == (rule == "matching"))


def test_joint_moves_on_the_complete_two_surfaces(pattern):
    # Project all 512 paired addresses onto the 8 residue columns.
    # No frequency decomposition or step update of the residue is used.
    L = 2
    n = L**3
    h, left, right = np.indices((n, n, n))
    expected = ((1+L**2)*left+L*h) % n
    paid = right == expected
    assert np.all(paid.sum(axis=1) == 1) and np.all(paid.sum(axis=2) == 1)
    difference = (right-expected) % n
    state = np.random.default_rng(2026120202).normal(size=(2, n, 2, 2))
    state = state[..., 0]+1j*state[..., 1]
    cube = state[:, difference]
    mixed = forecast.PITCHES["mixed"]
    result = np.zeros_like(cube)
    for step, y, w in zip(pattern.directions, pattern.steps, pattern.rate, strict=True):
        axes = (0, 1, 2)
        p = (np.eye(2)+np.tensordot(y, detector.transport.AXES, 1))/2
        phase = np.exp(1j*(y @ mixed)/n)
        result[1] += w*(cube[0]-phase*np.roll(cube[0], -step, axes)) @ p.T
        result[0] += w*(cube[1]-phase.conjugate()*np.roll(cube[1], step, axes)) @ p.T
    result[:, paid] += np.array([-1., 1.])[:, None, None]*cube[:, paid]/36
    via_residue = detector.operator(pattern, L, mixed, "matching") @ state.ravel()
    np.testing.assert_allclose(result, via_residue.reshape(state.shape)[:, difference],
                               atol=1e-13, rtol=0)


def test_free_limit_and_extra_bands(pattern):
    result = limit.run()
    series = result["series"]
    m = result["contact"]
    assert result["limit"][0][1] < m
    for name in ("rest", "mixed"):
        last = series["matching"][48][name]
        assert last["positive"]["retained"] > .9999999
        assert series["flat"][48][name]["positive"]["retained"] < .9995
    lines = series["matching"][48]["energies"]
    assert all(lo < v < hi for v, (lo, hi) in zip(lines, result["limit"], strict=True))
    assert np.ptp(lines[1:4]) < 1e-9
    assert np.ptp(series["flat"][48]["energies"][1:4]) > 4e-6
    coarse = limit.integral(pattern, 12)
    assert coarse[0] < result["integral"][0] < result["integral"][1] < coarse[1]


def test_decoder_rejects_bad_windows(pattern):
    with pytest.raises(ValueError, match="addition"):
        detector.decode(np.full(2, detector.meter.TRIALS//2), .01)
    with pytest.raises(ValueError, match="phase"):
        detector.decode(np.array([1., .5])*detector.meter.TRIALS, .001)
    with pytest.raises(ValueError, match="long phase"):
        detector.tail_bound(pattern, 4, np.zeros(3), cutoff=.1)
    with pytest.raises(ValueError, match="low line"):
        detector.tail_bound(pattern, 4, np.zeros(3), limit=.1)
    free = bands.folded(pattern, 2, np.zeros(3))
    with pytest.raises(ValueError, match="pole"):
        bands.Reduction(free, .03).pair(6.)
