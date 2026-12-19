"""Audit charge returns, noise removal and paired hand predictions on Spindle."""
from math import pi

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import ndtr

from ..chime import sphere
from ..unison import candidate
from . import charge_survey as cs, reunion, law
from .test_overlap_clock import nonlinear_history


def independent(info):
    """Propagate tags through the other endpoint's comparisons, including strict losses."""
    visits, pairs, _, _, _ = candidate.appointments(info)
    layers = sphere._layers(pairs, visits)
    words = sphere._codes(info).reshape(len(visits), -1, 3).astype(int)
    tag = np.where(np.array(info["initial_loads"]) == 1, -1, np.arange(len(visits)))
    tracks = {i:[i] for i in np.flatnonzero(tag >= 0)}
    for t in range(info["passes"]):
        for _, left, right, _, pos in layers:
            c = words[right, t, pos]
            old, new = c//27, c//3%3
            collision = abs(old-c//9%3) == 2
            tag[right[collision]] = -1
            tag[left[collision]] = -1
            move = (old != new) & ~collision
            x, y = left[move], right[move]
            tag[x], tag[y] = tag[y], tag[x]
        for home in np.flatnonzero(tag >= 0):
            tracks[tag[home]].append(int(home))
    result = []
    for initial, history in tracks.items():
        anchor = 0
        for end in range(1, len(history)):
            home = history[end]
            if history[end-1] != home and home in history[anchor:end]:
                i = history.index(home, anchor, end)
                result.append((info["initial_loads"][initial]-1, i, end, history[i:end]))
                anchor = end
    return sorted(result)


@pytest.mark.parametrize("key", cs.cf.bookings())
def test_complete_trips(key):
    info, _, signs = cs.cf.delivery(key)
    trips = cs.journeys(info, -signs)
    assert sorted(trips) == independent(info)
    w = cs.weights(signs.shape, trips)
    np.testing.assert_array_equal(w.sum(axis=1), 0)
    d = cs.overlap_power.receive(key, cs.cf.bookings()[key])
    m, v = cs.combine(d)
    # Diagonalize on the loop response range. The complementary directions are noiseless.
    u, q = np.linalg.eigh(d["U"])
    shrink = u/(6+u)
    expected = ((d["X"] @ q)*(1-shrink)+(d["Y"] @ q)*shrink) @ q.T
    np.testing.assert_allclose(m, expected, atol=1.e-10)
    np.testing.assert_allclose(v, (q*(6*shrink)) @ q.T, atol=1.e-10)
    np.testing.assert_allclose(m @ d["D"].T, d["delta"], atol=1.e-10)
    assert abs(w).max() <= 1


def test_convolution():
    # Integrate every reading over a full correlated detector distribution.
    x, w = np.polynomial.hermite.hermgauss(16)
    samples = np.stack(np.meshgrid(x, x, x), axis=-1).reshape(-1, 3)*np.sqrt(2)
    weights = np.prod(np.stack(np.meshgrid(w, w, w), axis=-1), axis=-1).ravel()/pi**1.5
    mean = np.array([.5, 1., -1.5])
    v = np.array([[.4, -.1, -.1], [-.1, .2, -.05], [-.1, -.05, .6]])
    u = samples @ np.linalg.cholesky(v).T+mean
    c = np.broadcast_to(v, (len(u), 3, 3))
    def integral(s):
        return np.exp(-(mean @ mean)*s*s/(24*(1+s*s)))
    for kind, target in zip(cs.KINDS, [-mean @ mean/18, integral(1.), quad(integral, 0., 1.)[0]],
                            strict=True):
        values, _ = cs.local(u, c, kind)
        assert abs(weights @ values-target) < 1.e-11
    with pytest.raises(ValueError):
        cs.local(mean[None], 24*np.eye(3)[None], "endpoint")


def test_gradients():
    edges = np.array([[0, 1, 2], [1, 3, 4], [2, 4, 5]])
    v = np.eye(6)*.3+.02
    m = np.arange(12).reshape(2, 6)/7
    w = np.array([[1., -1., 0.], [1., 0., -1.]])
    for kind in cs.KINDS:
        def score(z):
            return cs.contrast(z, v, edges, w, kind)
        delta = np.eye(12).reshape(-1, 2, 6)*1.e-5
        grad = np.array([(score(m+d)["total"]-score(m-d)["total"])/2.e-5 for d in delta])
        expected = grad @ np.kron(np.eye(2), v) @ grad
        assert abs(expected-score(m)["gradient"]) < 1.e-10
        assert score(m)["multiplicity"] == 2


def test_family():
    result = cs.report()
    sensitivity = result["sensitivity"]
    assert 30/700+2*407*ndtr(-4.5) < .05
    assert sensitivity["all"]["integrated"]["lower"] > .98
    for panel, count, value in (("clear", 265, 5.32782), ("after_five", 224, 4.21350)):
        r = sensitivity[panel]
        assert r["count"] == count
        assert r["endpoint"]["total"] == pytest.approx(value, abs=1.e-5)
        assert all(r[k]["lower"] < 0 < r[k]["upper"] for k in cs.KINDS)
    a = result["pooled"]["all"]
    assert a["count"] == 407 and a["away"] == 1030
    assert 18/400+2*407*ndtr(-4.5) < .05
    assert result["limit"]["energy"] < 89
    assert result["limit"]["delay"] < 1.7
    for kind, value, low in zip(cs.KINDS, (23.79331, 8.79669, 3.79348), (7.86, 2.89, 1.17),
                                strict=True):
        assert a[kind]["total"] == pytest.approx(value, abs=1.e-5)
        assert low < a[kind]["lower"] < low+.01
        for arm in ("vacancy", "double"):
            assert result["pooled"][arm][kind]["lower"] < 0
    assert a["endpoint"]["batches"] == 310
    assert a["integrated"]["batches"] == 1896
    assert all(r["all"]["estimate"]["endpoint"]["total"] > 0
               for r in result["histories"].values())


@pytest.mark.parametrize("key", cs.cf.bookings())
def test_meetings_within_each_journey(key):
    from ..unison import charge_modes, charge_paths

    info, _, signs = cs.cf.delivery(key)
    marks = cs.meeting_mask(info)
    words = sphere._codes(info).reshape(len(info["faces"]), -1, 3).astype(int)
    contacts = charge_modes.contacts(info)
    sequence = np.array(contacts).T[charge_paths.order(contacts)].tolist()
    # Follow the arriving mark one appointment at a time, reading the
    # two endpoints separately and checking every intervening location.
    for mark, start, end, path in cs.journeys(info, signs):
        x = path[0]
        for t, home in enumerate(path, start):
            assert x == home
            hit = False
            for i, j, a, b in sequence:
                if x != i and x != j:
                    continue
                if x == j:
                    i, j, a, b = j, i, b, a
                c = words[i, t, a]
                assert c//27 == mark+1
                if words[j, t, b]//27 == mark+1:
                    hit = True
                if c//27 != c//3 % 3:
                    assert words[j, t, b]//3 % 3 == mark+1
                    x = j
            assert hit == marks[t, home]
        assert x == path[0] and t+1 == end


def test_reunion():
    r = reunion.report()
    assert r["count"] == 331 and r["signs"] == 1483
    assert r["trials"]["fixed"]["log_surprise"] == 0.
    assert r["trials"]["integrated"]["batches"] == 36
    assert r["trials"]["endpoint"]["batches"] == 7
    assert r["trials"]["unit_endpoint"]["native_signs"]["log_gain"] == pytest.approx(.00746694)
    # Rebuild the most separated example with the spectral trajectory and
    # compare an explicit joint antisymmetric amplitude with the phase formula.
    d = r["example"]
    assert (d["key"], d["home"], d["opening"], d["closing"]) == ("L2-9093", 309, 3, 13)
    _, _, power = nonlinear_history(*cs.cf.delivery(d["key"]))
    m = np.exp(-power/48)
    labels = np.arange(d["opening"]-1, d["closing"])
    moving, waiting = m[labels, d["path"]].sum(), m[labels, d["home"]].sum()
    assert abs(waiting-moving-d["gap"]["endpoint"]) < 2.e-8
    eigen, basis = np.linalg.eigh(law.G)
    initial = np.kron(basis[:, 0], basis[:, -1])-np.kron(basis[:, -1], basis[:, 0])
    def advance(elapsed):
        return (basis*np.exp(-1j*eigen*pi/6*elapsed)) @ basis.T.conj()
    final = np.kron(advance(moving), advance(waiting)) @ initial
    p = abs(np.vdot(initial, final)/2)**2
    assert abs(p-np.cos(cs.clock.RHO*pi/12*(moving-waiting))**2) < 1.e-12
