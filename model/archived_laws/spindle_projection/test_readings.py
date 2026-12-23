"""Independent checks on the short histories in the native OPH archive."""

import numpy as np
import pytest
from model.candidate_laws.unison_spindle.separated_charge import measure
from model.candidate_laws.unison_loom import connection
from . import ahead, travel as t, replay


@pytest.fixture(scope="module")
def record():
    _, info, tape, s, _ = next(measure.matched(measure.archives()))
    grid = t.reader.layout(info)
    codes = t.two_codes(grid, info)
    d = tape["lo"] - tape["hi"]
    one = t.first(grid, codes[0], d[0])
    two = t.second(grid, one, codes[1], d[1])
    return info, grid, d, s, one, two


def test_update():
    rng = np.random.default_rng(16)
    x = rng.normal(size=(64, 5)) + 1j * rng.normal(size=(64, 5))
    x /= np.linalg.norm(x, axis=1, keepdims=True)
    view = t.rays(np.arange(len(x)))
    sign = np.tile([-1, 1, 1, -1], 16)
    new = replay.update(x, view, sign)
    amp = np.sum(new * view.conj(), axis=1)
    np.testing.assert_allclose(abs(amp) ** 2, sign > 0, atol=1e-14)
    np.testing.assert_allclose(replay.update(new, view, sign), new, atol=1e-14)
    # A reset into just one negative vector also repeats but would fail this.
    for j in (1, 2, 4):
        plane = np.tile(np.eye(5)[j], (len(x), 1))
        np.testing.assert_array_equal(
            replay.update(plane, view, -np.ones(len(x))), plane
        )


def test_native(record):
    info, g, d, s, one, two = record
    u = connection.turns(g.port, d[0])
    links, _ = connection.Mesh(info).step(u, np.zeros_like(u), one.route.gain)
    np.testing.assert_allclose(links, one.links, atol=1.0e-12)
    hand = t.memory(one, s[0], "spindle")
    a = t.observations(one, two, hand, s, "spindle")
    design = t.clock.design(info, d[:52], s[:52], native=True)
    end = design[design["write"] == 2]
    selected = one.route.hops[two.origin[end["receiver"]]] > 0
    forecast = t.clock.chance(end[selected], np.pi / 6, t.clock.RHO * np.pi / 6)
    # clock.chance scores the sign actually observed.
    np.testing.assert_allclose(
        forecast, np.where(a["y"], a["reset"], 1 - a["reset"]), atol=1.0e-12
    )
    np.testing.assert_array_equal(end[selected]["plus"], a["y"])
    with pytest.raises(ValueError):
        t.memory(one, np.zeros_like(s[0]), "spindle")


def test_branch(record):
    _, g, d, s, one, two = record
    star = ahead.stars(g)
    assert len(set(star.sites.ravel())) == star.sites.size
    order = (d[1, star.edges] > 0) == star.lower
    pick = order @ np.array([4, 2, 1])
    ask, last = ahead.branches(star, one.load)
    i = np.arange(len(pick))
    target = star.sites[:, 0]
    np.testing.assert_array_equal(two.read[target], ask[i, pick])
    np.testing.assert_array_equal(two.origin[target], star.sites[i, last[i, pick]])
    words = t.memory(one, s[0], "spindle")
    pred = ahead.forecast(star, one, words, s[0], "spindle")
    h1 = ahead.reveal(pred, two, s[1])
    h2 = ahead.reveal(pred, two, -s[1])
    for key in ahead.MODELS:
        np.testing.assert_array_equal(h1[2][key], h2[2][key])
    assert np.all(pred.plus >= -1.0e-12) and np.all(
        pred.plus <= pred.chance[..., None] + 1.0e-12
    )


def test_integration(record):
    """Check all orders by propagating densities forward with independent quadrature."""
    _, grid, _, sign, one, _ = record
    star = ahead.stars(grid)
    ask, last = ahead.branches(star, one.load)
    words = t.advance(t.memory(one, sign[0], "spindle"), "spindle")
    states = words[star.sites]
    density = states[:, :, :, None] * states[:, :, None, :].conj()
    initial = np.broadcast_to(density[:, 0, None], (len(states), 8, 5, 5))
    q = initial.copy()
    nodes, weights = np.polynomial.legendre.leggauss(55)
    x = (nodes + 1) * 6
    weights *= 6 * np.exp(-x * x / 2) * np.sqrt(2 / np.pi)
    for j in range(3):
        h = t.ports.H[grid.port[star.edges[:, j]]]
        L = one.links[star.edges[:, j]].copy()
        L[star.lower[:, j]] = t.ADJ(L[star.lower[:, j]])
        plus = t.reader.pulses(
            np.repeat(h, len(x), axis=0), np.tile(x, len(h))
        ).reshape(len(h), len(x), 5, 5)
        for k in range(8):
            u = plus if ahead.ORDERS[k, j] > 0 else t.ADJ(plus)
            r = u @ q[:, k, None] @ t.ADJ(u)
            v = L[:, None] @ t.ADJ(u)
            peer = v @ density[:, j + 1, None] @ t.ADJ(v)
            q[:, k] = np.einsum(
                "i,jikl->jkl",
                weights,
                np.where((last[:, k] == j + 1)[:, None, None, None], peer, r),
            )
    v = t.rays(star.sites[:, 0])[:, None, :, None]
    p = (t.ADJ(v) @ q @ v)[:, :, 0, 0].real
    joint = np.einsum("hi,hij->hj", p * ask, last[..., None] == np.arange(4)) / 8
    test = ahead.forecast(
        star, one, t.memory(one, sign[0], "spindle"), sign[0], "spindle"
    )
    np.testing.assert_allclose(test.plus[:, :, 0], joint, atol=2.0e-12, rtol=0)
