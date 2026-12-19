"""Audit the force comparison on individual contacts, including shared errors."""
import numpy as np
import pytest
from numpy.polynomial import polynomial as poly

from ...unison_loom import balance, reader
from .. import charged_flight
from . import direct, gain, journeys, private_contacts


@pytest.fixture(scope='module')
def archive():
    info, tape, h = charged_flight.delivery('L2-7093')
    record = 'reference', info, tape, h, h
    return record, private_contacts.sample(record)


def test_which_contacts_enter(archive, monkeypatch):
    record, (_, b, counts, rows) = archive
    key, info, tape, h, _ = record
    mesh = reader.layout(info)
    mask = h != 0
    _, _, owner, _ = journeys.select(info, mask)
    d, _, f, _, _, _, o, c, z, _ = balance.observations(info, tape, mask)
    expected = []
    for t, home in zip(*np.nonzero(owner), strict=True):
        assert t > 0
        for e in np.flatnonzero(d[home]):
            peer = sum(mesh.pair[e])-home
            if not f[t, e] and not owner[t, peer]:
                expected.append((t, e, home, owner[t, home], mask[t, home]))
    observed = zip(*(rows[k] for k in ('time', 'edge', 'address', 'role', 'moving')), strict=True)
    assert sorted(expected) == sorted(observed)
    assert counts['kept'] == len(expected)
    for i, (t, e) in enumerate(zip(rows['time'], rows['edge'], strict=True)):
        assert rows['closing'][i] == c[t-1, e]-c[t, e]
        assert rows['opening'][i] == o[t, e]-o[t+1, e]
        assert rows['force'][i] == pytest.approx(z[t]@b[e])
    # Suppress the forecast and flip every sign. The direct force reader remains usable.
    monkeypatch.setattr(reader, 'replay', lambda *a, **k: pytest.fail('unexpected forecast'))
    other = private_contacts.sample((key, info, tape, -h, -h), forecast=False)[-1]
    assert set(other) == set(rows)-{'guide'}
    for k in other:
        np.testing.assert_array_equal(other[k], rows[k])


def test_gaussian_elimination_without_a_forecast(archive):
    _, (_, b, _, rows) = archive
    keep = gain.groups(rows)['traveller']
    ids = np.flatnonzero(keep)
    ids = ids[np.lexsort((rows['time'][ids], rows['edge'][ids]))]
    t, e = rows['time'][ids], rows['edge'][ids]
    # Build these two covariances by direct endpoint and corner matching.
    step = t[:, None]-t
    electric = (e[:, None] == e)*(3.*(step == 0)-1.5*(abs(step) == 1))
    loops = (step == 0)*(b[e]@b[e].T)*(3*balance.ALPHA)
    _, x, y, cx, cy, adjust = direct.instruments(rows, b, keep)
    np.testing.assert_allclose(cx.toarray(), electric)
    np.testing.assert_allclose(cy.toarray(), loops, atol=1.e-14)
    transform = np.linalg.solve(electric, loops).T
    np.testing.assert_allclose(electric@transform.T, loops, atol=1.e-14)
    np.testing.assert_allclose(adjust, transform@x, atol=1.e-13)
    score, variance = direct.coefficients(rows, b, keep)
    for v in (0., .1, .5, .99, 1.):
        w = (1-v)*y+v*adjust
        for edge in set(e):
            w[e == edge] -= w[e == edge].mean()
        assert poly.polyval(v, score) == pytest.approx(w@((1-v)*x-v*y))
        assert poly.polyval(v, variance) == pytest.approx(w@((1-v)**2*electric+v*v*loops)@w)


def test_calibration_boundaries_and_disconnected_rates():
    # A test excluding rates near one but allowing zero and unbounded rates.
    parts = direct.invert(np.array([0., 1., -1.]), np.array([.0001, 0., 0., 0., 0.]))
    assert len(parts) == 2 and parts[0][0] == 0 and parts[-1][-1] is None
    assert parts[0][1] < 1 < parts[1][0]
    assert gain.unbounded(-1., -3., -5.) == [[0., 1.], [5., None]]
    assert gain.unbounded(0., -1., -4.) == [[0., 2.]]
    assert gain.unbounded(0., 0., 1.) == []
    assert gain.possible([(0., 0., 0., 0., 0., 1., 1.)]) == [[0., None]]
    assert gain.possible([(1., -1., 0., 0., 0., .1, .1)]) == []


def test_products_allow_a_different_gain_at_every_contact(archive):
    _, (_, b, _, rows) = archive
    # Give all contacts their own gain, loop offset and electric offset.
    edge = rows['edge']
    ratio = 1.7
    role = gain.groups(rows)
    latent = rows['guide']
    value = (1+edge/100.)*np.where(role['quiet'], ratio, 1.)*latent
    measured = dict(rows, opening=value+edge, closing=value-edge/4, force=latent-edge/2)
    a, c = [gain.project(measured, role[k], 'predicted', len(b)) for k in ('quiet', 'crossing')]
    assert np.linalg.norm(a.x*c.y) > 1.e-6
    np.testing.assert_allclose(a.x*c.y, ratio*c.x*a.y, atol=1.e-10)
    rings = 3*balance.ALPHA*(b@b.T)
    aa, ac, cc = [gain.covariance(i, j, rings) for i, j in ((a, a), (a, c), (c, c))]
    p = gain.product(a, c, aa, ac, cc)
    for v in (0., .1, .5, 1.):
        # Directly stack the derivatives on all electric levels and corner errors.
        field = (1-v)*a.levels.multiply(c.y)-v*c.levels.multiply(a.y)
        loop = ((1-v)*c.weights.multiply(a.x)-v*a.weights.multiply(c.x))@b
        norm = field.power(2).sum()+3*balance.ALPHA*np.sum(loop**2)
        xx, xy, yy = p['gradient']
        assert norm == pytest.approx((1-v)**2*xx-2*v*(1-v)*xy+v*v*yy)
