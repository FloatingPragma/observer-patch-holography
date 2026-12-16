"""Check the amplitudes independently on a complete neighbourhood and on the survey."""

from itertools import product
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.linalg import expm

from .. import electric, reader, survey
from . import carrier, experiment, law, planes, response, spectrum


def local(wall=False):
    # A complete neighbourhood, its surrounding edges and no artificial outside sites.
    steps = [(0., a, b) for a, b in product((-1, 1), repeat=2)]
    for a, b in product((-1, 1), repeat=2):
        steps.extend([(a*np.sqrt(3), b, 0), (a*np.sqrt(3), 0, b)])
    steps.extend([(0, 0, 2), (0, 0, -2), (0, 2, 0), (0, -2, 0)])
    x = np.array([(0, 0, 0)]+steps)/2
    edges = []
    count = []
    for i, j in zip(*np.triu_indices(len(x), 1)):
        d = x[j]-x[i]
        if min(np.linalg.norm(d-x[1:], axis=1)) < 1e-10:
            edges.append((i, j))
            count.append(1 if d @ d < .6 else 2)
    data = SimpleNamespace(positions=x, edges=np.array(edges), count=np.array(count), arrival=.25)
    return law.Current(data, np.linspace(.1, .4, len(x)), wall)


@pytest.mark.parametrize("wall", [False, True])
def test_gauge_and_amplitudes(wall):
    m = local(wall)
    rng = np.random.default_rng(108)
    phase = rng.normal(size=len(m.w))
    f = rng.normal(size=m.n)
    u = np.exp(1j*np.tile(f, 2))
    h = m.operator(phase).toarray()
    changed = m.operator(phase+(f[m.b]-f[m.a])[:len(m.w)]).toarray()
    np.testing.assert_allclose(changed, u[:, None]*h*u.conj(), rtol=0, atol=1e-13)
    j = m.instrument(phase)
    np.testing.assert_allclose((j.conj().T @ j).toarray(), h, atol=1e-13, rtol=0)
    # A common *complex* phase in a record row changes no transfer probability.
    values, states = np.linalg.eigh(h)
    expected = np.sin(np.sqrt(values[0])*np.array([2, 4]))**2
    np.testing.assert_allclose(reader.taps(1j*j, states[:, 0]), expected, atol=1e-13)
    v = rng.normal(size=len(h))+1j*rng.normal(size=len(h))
    np.testing.assert_allclose(m.operator(-phase) @ spectrum.partner(v),
                               spectrum.partner(h @ v), atol=1e-13)
    with pytest.raises(ValueError):
        m.operator(phase[:-1])


def test_projection_and_index():
    m = local()
    h = m.operator()
    values = np.linalg.eigvalsh(h.toarray())
    pair, e, _ = spectrum.solve(h)
    assert e == pytest.approx(values[0])
    result = spectrum.index(h, (values[1]+values[2])/2)
    assert result["negative"] == 2 and result["error"] < 1e-10
    for phase in m.area(0).T:
        delta = 1e-5
        plus = m.instrument(delta*phase)
        minus = m.instrument(-delta*phase)
        derivative = (plus.conj().T @ plus-minus.conj().T @ minus)/(2*delta)
        np.testing.assert_allclose(derivative.toarray(), m.operator(phase, tangent=True).toarray(),
                                   atol=1e-10, rtol=0)
        # Compare with a dense chronological echo including the reference.
        tap, _ = response.pulse(m, pair, e, phase)
        expected = 0.
        for sign in (-1, 1):
            u = expm(-1j*response.STOP*m.operator(sign*response.FIELD*phase).toarray())
            base = expm(1j*response.STOP*h.toarray())
            a = pair.conj().T @ base @ u @ pair
            expected += sign*(a.conj().T-a)/(4j)
        np.testing.assert_allclose(tap, expected, atol=1e-13)


def test_time_reversal_with_charge_fixed():
    m = local()
    phase = m.area(0) @ [1., 2., -1.]
    h = m.operator(phase)
    held = carrier.encode(h)
    # Compare against an independent decomposition into arm parity bands.
    low = np.linalg.eigvalsh(h.toarray())
    target = np.sort(np.r_[low, low+np.pi/2])
    np.testing.assert_allclose(np.linalg.eigvalsh(held.toarray()), target, atol=1e-13)
    indices = np.arange(held.shape[0])
    v = np.cos(indices)+1j*np.sin(2*indices)

    def reverse(z):
        return np.concatenate([spectrum.partner(arm) for arm in np.split(z, 2)])

    np.testing.assert_allclose(reverse(reverse(v)), -v)
    negative = carrier.encode(m.operator(-phase))
    np.testing.assert_allclose(negative @ reverse(v), reverse(held @ v), atol=1e-13)
    before = abs(v.reshape(2, 2, -1))**2
    after = abs(reverse(v).reshape(2, 2, -1))**2
    np.testing.assert_allclose(before.sum(axis=1), after.sum(axis=1))
    assert not np.allclose(before[0, 0], after[0, 0])


def test_order_counts():
    # Keep both success and failure branches in an explicit unitary extension.
    taps = []
    for axis, scale in zip(law.AXES, (.02, .03, .04)):
        a = scale*axis
        b = np.sqrt(1-scale**2)*law.I
        u = np.block([[a, b], [b, -a]])
        r = np.diag([1, 1, -1, -1])
        q = -u @ r @ u.conj().T @ r
        trial = np.linalg.matrix_power(q, 4) @ u
        target = np.sin(9*np.arcsin(scale))*axis
        np.testing.assert_allclose(trial[:2, :2], target, atol=1e-13)
        taps.append(a)
    out = response.orders(taps, 4)
    assert out["reversed"] == pytest.approx(1.)
    assert out["handed"] == pytest.approx(1.)
    assert out["triple"] == pytest.approx(np.prod(out["accepted"]))
    with pytest.raises(ValueError):
        response.orders([0*law.I]*3, 0)


def test_current_release():
    data = survey.recover()
    assert planes.rectangles(data) == dict(count=6395, example=[0, 5, 4, 6])
    table, err, _ = electric.network(data, data.homes[0])
    prices = electric.price(table, np.ones(len(table)))
    result = experiment.trial(data, data.homes[0], prices, 4*err+1e-12, False, False)
    assert .1592261 < result["energy"] < .1592262
    assert .16417 < result["reference"] < .16418
    assert result["detector"]["sample"]["compatible"]
    trial = result["motion"]
    assert .0022 < min(trial["strengths"]) < max(trial["strengths"]) < .007
    assert max(trial["ratios"]) < .09
    assert trial["trial"]["error"] < 1e-5
    assert .99 < trial["orders"]["reversed"] < .995
    assert trial["orders"]["handed"] < -.95
    assert trial["orders"]["unfiltered"] < 5e-6
    assert trial["time_scale"]["error"] > .34
    assert trial["tag"]["sharp_spread"] > .03
    assert trial["tag"]["attached_spread"] < 1e-13
    tag = trial["tag"]
    assert 8e-5 < tag["accepted"] < 9e-5
    same, opposite = tag["scores"]
    # Orthogonal filtered partners give complementary squared overlaps.
    # Their mean is the mixed tag score +1/4 at the same admission.
    mixed = carrier.frequencies(tag["accepted"], .25)
    np.testing.assert_allclose(np.mean([same, opposite], axis=0), mixed, atol=1e-13)
    assert 0 < same[0] < 3e-7 < 2e-5 < opposite[0]
    assert sum(opposite) == pytest.approx(1.)
    assert (1-opposite[0])**(2**20) < 3e-10
    assert carrier.frequencies(tag["accepted"], .5)[0] == 0
