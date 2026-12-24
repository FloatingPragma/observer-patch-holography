"""Cross-check carried charge clocks with independent contacts, group turns and box tests."""
from itertools import product

import numpy as np
import pytest

from ..chime import ports, sphere
from ..unison_weave import law as weave
from . import charge_clock as cc, clock_fit as cf, connection as cn, launch_interval as li


def serial(key, stop, quiet, moving, extra):
    """Advance the five components in the original appointment order and count crossings."""
    info, tape, mask, transfers, *_ = cc.packet(key)
    visits, pairs, indices, port = weave.setup(info)
    mesh = cn.Mesh(info)
    n = len(visits)
    codes = sphere._codes(info).reshape(n, -1, 3).astype(int)
    psi = np.tile(weave.PLUS, (n, 1))
    e = np.zeros((len(indices), 5, 5), complex)
    prob, alive, count, ages = [], [], [], []
    age = np.zeros(n, int)
    for t, flux in enumerate(transfers[:stop]):
        z = (tape['lo'][t]-tape['hi'][t])*np.sqrt(1/3)/2
        a = np.expm1(1j*z)[:, None, None]
        pulse = np.eye(5)+a*ports.P[port]+a.conj()*ports.Q[port]
        if t == 0:
            links = pulse
        age += 1
        psi[:, 3:] *= np.exp(-1j*quiet)
        hops = np.zeros(n, int)
        charge = codes[:, t, 0]//27-1
        for (i, j), edge in zip(pairs, indices, strict=True):
            left = pulse[edge] @ psi[i]
            right = pulse[edge].conj().T @ psi[j]
            word = codes[i, t, visits[i].index(j)]
            if flux[edge] and abs(word//27-word//9 % 3) == 1:
                for k, hand in ((i, left), (j, right)):
                    angle = extra if hops[k] else moving-quiet
                    hand[3:] *= np.exp(-1j*angle)
                hops[i], hops[j] = hops[j]+1, hops[i]+1
                age[i], age[j] = age[j], age[i]
                charge[i], charge[j] = charge[j], charge[i]
                left, right = links[edge].conj().T @ right, links[edge] @ left
            elif flux[edge]:
                charge[i] = charge[j] = 0
            psi[i], psi[j] = left, right
        active = np.flatnonzero(mask[t])
        prob.extend(abs((weave.TEST[active % 2].conj()*psi[active]).sum(1))**2)
        alive.extend(charge[active] != 0)
        count.extend(hops[active])
        ages.extend(age[active])
        psi[active], age[active] = weave.PLUS, 0
        links, e = mesh.step(links, e, flux)
    return tuple(map(np.array, (prob, alive, count, ages)))


@pytest.fixture(scope="module")
def panels():
    return [cc.read(f'L2-{s}', 60) for l, s in cc.BOOKINGS if l == 2]


def test_transport_and_numerical_window(panels):
    for (d, _), (l, s) in zip(panels, cc.BOOKINGS[4:], strict=True):
        quiet, motion, extra = .41, .68, -.2
        p, survive, count, age = serial(f'L{l}-{s}', 60, quiet, motion, extra)
        np.testing.assert_array_equal(survive, d['survived'])
        np.testing.assert_array_equal(count, d['hops'])
        np.testing.assert_array_equal(age, d['age'])
        theta = quiet*(age-1)+np.where(count, motion, quiet)+extra*np.maximum(0, count-1)
        forecast = cf.plus(d, theta)
        for end, atol in [(24, 1.e-10), (60, 1.e-5)]:
            use = d['write'] <= end
            np.testing.assert_allclose(forecast[use], p[use], rtol=0, atol=atol)
        assert np.all(d['hops'][survive] >= 1)


def test_two_angle_cover(panels):
    d = panels[0][0]
    active = d[d['survived']][:80]
    for k in (active['age']-1, active['hops']-1):
        grid = 97
        step = 2*np.pi/grid
        for start, ll, upper in cc.tiles(active, k, grid):
            rows = np.arange(start, start+len(ll))
            for u, v in product([-.5, 0., .5], repeat=2):
                # Exercise a diagonal wrap as well as cells near 0.
                columns = (5-rows) % grid
                x = step*((columns+u)[:, None]+np.outer(rows+v, k))
                p = cf.plus(active, x)
                score = np.log(np.where(active['plus'], p, 1-p)).sum(1)
                j = np.arange(len(ll)), columns
                if u == v == 0:
                    np.testing.assert_allclose(score, ll[j], atol=1e-10)
                assert np.all(score <= upper[j])
    with pytest.raises(ValueError):
        cc.compare(d, .5)
    with pytest.raises(ValueError):
        cc.compare(active, .5, extra='hops')


def test_independent_detectors(panels):
    key = 'L2-6093'
    info, tape, _, j, o, c, *_ = cc.packet(key)
    diff = tape['lo'][0]-tape['hi'][0]
    d, f = panels[0]
    reader = cf.design(info, diff[None], opening_only=True, stop=1)
    np.testing.assert_allclose(reader['cross'], d['cross'][d['write'] == 1], atol=1e-13)
    # Changing the tested outcomes leaves the predictor and contrasts untouched.
    g = li.instrument(info, diff, j[0], -c[0], o[1], -tape['rate'][1])
    assert f.impulse != g.impulse
    np.testing.assert_array_equal(g.observed, -f.observed)
    for name in ['filter', 'phi', 'current', 'force']:
        np.testing.assert_array_equal(getattr(f, name), getattr(g, name))
    np.testing.assert_allclose(f.current, np.rint(f.current))
    # With a different action weight, the direction still kills the noiseless
    # second mean. Check using the other force and exponential implementation.
    mesh = cn.Mesh(info)
    _, _, _, port = weave.setup(info)
    a = np.expm1(1j*diff*np.sqrt(1/3)/2)[:, None, None]
    U = np.eye(5)+a*ports.P[port]+a.conj()*ports.Q[port]
    for kick, drift in [(.21, .53), (.5, .15), (1/3, 1/3), (.25, 4.)]:
        e = j[0, :, None, None]*cn.Y-kick*mesh.force(U)
        link = U @ cn.drift(3*drift*e)
        trace = cn.channels(mesh.loops(link))
        y = trace[:, 2]+1j*trace[:, 3]
        z = np.exp(.5j*(f.phi+drift*(f.current-kick*f.force)))
        np.testing.assert_allclose((z*y).imag, 0., atol=1e-11)
        if kick == drift == 1/3:
            np.testing.assert_allclose(f.filter, y, atol=1e-12)


def test_interval_enclosures(panels):
    f = li.pool([field for _, field in panels])
    rng = np.random.default_rng(1284)
    centres = rng.uniform([.25, .02], [.37, 7.99], (80, 2))
    centres[:2] = 1/3
    r = np.geomspace(.01, 1e-7, len(centres))[:, None]
    boxes = np.stack((centres-r, centres+r), axis=-1).reshape(-1, 4)
    lower, upper = li.bounds(f, boxes)
    for u, v in product([-1, 0, 1], repeat=2):
        scores = [li.statistic(f, b, d) for b, d in centres+r*[u, v]]
        assert np.all(lower <= scores) and np.all(scores <= upper)
    # The reference can make the projected direction exactly zero.
    assert li.statistic(f, 1/3, 1/3) < -2*np.log(cc.ALPHA)
    for depth in (4, 6):
        result = li.ranges(f, cc.ALPHA, depth=depth)
        for col in ('d', 'b', 'period'):
            lo, hi = result[col]
            assert lo < 1/3 < hi
        if depth == 6:
            assert .09 < result['period'][0] and result['period'][1] < .45


def test_hand_domains_and_distinguishing_records(panels):
    ref = .5253441048502933
    d = np.concatenate([a for a, _ in panels])
    first = d[d['write'] == 1]
    measured = cc.hand(first[first['survived']], ref)
    assert (measured['n'], measured['plus']) == (207, 60)
    assert measured['gain'] == pytest.approx(11.82381, abs=1e-4)
    threshold = -np.log(cc.ALPHA)
    for count, hands in ((1908, d), (1426, np.concatenate([a for a, _ in panels[1:]]))):
        alive = hands[hands['survived'] & (hands['write'] <= 24)]
        assert len(alive) == count
        assert not alive['lone'].any()
        for grid in (512, 768):
            dwell = cc.compare(alive, ref, grid=grid)
            routes = cc.compare(alive[alive['age'] == 1], ref, extra='hops', grid=grid)
            assert dwell['gain_vs_no_motion'] > threshold > dwell['gain_vs_equal']
            assert (dwell['gain_vs_no_extra'] > threshold) == (count == 1908)
            assert routes['gain_vs_equal'] > threshold > routes['gain_vs_no_extra']
            assert routes['extra'][0][0] == 0
    last = cc.hand(d[d['survived'] & d['lone']], ref)
    assert last['n'] == 62 and last['intervals'][0][0] == 0
