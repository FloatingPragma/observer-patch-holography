"""Only supplied reader settings and acquired records enter the three fits."""

from math import pi

import numpy as np
import pytest
from scipy.sparse.linalg import expm_multiply

from . import inertia, loop, occupied, recoil
from .contacts import COORDS, RATE, REST, SITES, Release, axes, port, rates
from .read import motion
from .tree import Tree


def contains(interval, target):
    assert interval[0] <= target <= interval[1]


@pytest.mark.parametrize("stock,price", ((4, 0), (1, 1/216), (5, 1/24)))
def test_same_clock_three_stocks(stock, price):
    s = Release(Tree(stock=stock, lead=3), full=True)
    contains(motion(rates(s))["offset"], price)
    for hole in (True, False):
        reports = recoil.experiment(s, hole=hole, fitted=(0., 1.))
        contains(recoil.read(reports, 1e-10), -price if hole else price)
    if stock == 4:
        with pytest.raises(ValueError):
            occupied.sea(s)
        with pytest.raises(ValueError):
            inertia.read(*inertia.measure(s.tree), 1e-10)
    else:
        contains(inertia.read(*inertia.measure(s.tree), 1e-10)["energy"], price)


def test_quadrature_clock_rejects_bad_records():
    s = Release(Tree(), full=True)
    tables = recoil.experiment(s)
    with pytest.raises(ValueError, match="ambiguous"):
        recoil.read(tables, 1e-10, delays=(256,))
    with pytest.raises(ValueError, match="neighbour"):
        recoil.read({1: tables[1]}, 1e-10)
    tables[4][:] = .5
    with pytest.raises(ValueError, match="visibility"):
        recoil.read(tables, 1e-10)


def test_internal_bias_reverses_the_signed_clock_without_moving_the_lines():
    pairs = []
    for bias, price in ((1, 1/72), (2, -1/72)):
        t = Tree(bias=bias)
        t.move(t.a, t.tips[0])
        assert t.cut(0) == -3
        t.move(t.tips[0], t.a)
        s = Release(t)
        pairs.append(rates(s))
        contains(recoil.read(recoil.experiment(s), 1e-10), price)
        if price > 0:
            np.testing.assert_allclose(occupied.weigh(s)["relative"], price, rtol=0, atol=1e-10)
        else:
            with pytest.raises(ValueError, match="tips"):
                occupied.sea(s)
    np.testing.assert_allclose(*pairs, rtol=0, atol=1e-12)
    # Two internal edges can cancel their electric difference exactly.
    s = Release(Tree(bias=3, split=2))
    contains(motion(rates(s))["offset"], 0)
    contains(recoil.read(recoil.experiment(s, fitted=(0., 1.)), 1e-10), 0)


def test_counted_clock_inertia_and_response():
    t = Tree()
    s = Release(t, full=True)
    record = recoil.sample(s)
    for name in ("extra", "hole"):
        for key in ("ideal", "sampled"):
            a, b = record[name][key]
            contains((a, b), (-1 if name == "hole" else 1)/24)
            assert b-a < .00022
    current = inertia.sample(t)
    for key in ("ideal", "sampled"):
        contains(current[key]["energy"], 1/24)
        contains(current[key]["inertia"], 1/(24*RATE**2))
        assert current[key]["inertia"][0] > .05
    report = loop.compare(t, 0)
    hits = loop.sample(report["observed"], motion(rates(s))["speed"], report["angle"])
    contains(hits["ratio"], 2)
    assert hits["ratio"][1]-hits["ratio"][0] < .025


@pytest.mark.parametrize("axis", range(3))
def test_direction_and_sign(axis):
    for tree, price in ((Tree(lead=2), 1/24), (Tree(split=2), 1/12)):
        for hole in (True, False):
            p, path, ports = inertia.measure(tree, axis, hole=hole)
            fit = inertia.read(p, path, ports, 1e-10)
            contains(fit["energy"], price)
            contains(fit["inertia"], price/RATE**2)
            with pytest.raises(ValueError):
                inertia.read(p, path[::-1], ports, 1e-10)
            with pytest.raises(ValueError):
                inertia.read(p, path, ports[..., ::-1], 1e-10)
    for tree, angle in ((Tree(), pi/8), (Tree(stock=1), -pi/24)):
        r = loop.compare(tree, axis)
        assert abs(r["angle"]-angle) < 1e-14
        pre, err = np.array(r["forecast"]).transpose(2, 0, 1)
        assert np.all(abs(pre-r["observed"]) < err)
        assert np.max(abs(pre[::-1]-r["observed"])) > .05
        contains(r["ratio"], 2)


def test_loop_does_not_follow_from_cable_phases_or_unpolarized_paths():
    # A phase on each tree edge telescopes to a difference of endpoint potentials.
    t = Tree()
    potential = np.random.default_rng(42).normal(size=(4, 4, 4))
    phase = np.array([(np.roll(potential, -1, axis=j)-potential).ravel() for j in range(3)])
    assert abs(loop.infer_angle(loop.survey(phase, 0), 0)) < 1e-14
    assert np.count_nonzero(loop.settings(Tree(stock=4))) == 0
    phase = loop.settings(t)
    unpolarized = loop.response(Release(t, polar=False, phase=phase), 0)
    np.testing.assert_allclose(*unpolarized, rtol=0, atol=1e-12)
    phase[1, 0] = 0
    with pytest.raises(ValueError):
        loop.infer_angle(loop.survey(phase, 0), 0)


def test_pulse_full_occupied_background():
    t = Tree()
    base = Release(t)
    s = Release(t, phase=loop.settings(t))
    filled = occupied.sea(base)
    spin = np.linalg.eigh(axes()[2])[1]
    incoming = np.column_stack([filled, port(REST)[:, :2] @ spin])
    x = COORDS[:, 0]*pi/2
    mask = (np.exp(1j*x)+1j*np.exp(-1j*x))/np.sqrt(2)
    kicked = incoming*np.tile(np.repeat(mask, 2), 2)[:, None]
    np.testing.assert_allclose(kicked[:, -2:], loop.launches(0, False), rtol=0, atol=1e-13)
    for j in (1, 2):
        out = expm_multiply(-1j*j*s.h, kicked)[2*SITES:]
        ref = np.linalg.norm(out[:, :-2])**2
        differences = [np.linalg.norm(out[:, [*range(filled.shape[1]), k]])**2-ref
                       for k in (-2, -1)]
        np.testing.assert_allclose(differences, loop.response(s, 0)[:, j-1], rtol=0, atol=1e-11)
