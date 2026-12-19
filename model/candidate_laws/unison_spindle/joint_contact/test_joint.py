"""Cross-check the winding tests without consulting the test preparations."""

from itertools import product
import json

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.chime import ports
from model.candidate_laws.unison_spindle import clock
from model.candidate_laws.unison_spindle.joint_contact import (
    audit, bounds, local, panel, response, study,
)


@pytest.fixture(scope='module')
def archive():
    # Held out from this experiment. Use actual delivered controls to
    # compare the two reconstruction algorithms on a small settlement.
    key = 'L1-6092'
    root = panel.HERE.parent
    entry = json.loads((root/'manifest.json').read_bytes())[key]
    info, tape, sign, _ = study.read(root/'records'/key, entry, 1)
    return info, tape, np.stack((sign,)*3)


@pytest.fixture(scope='module')
def rows(archive):
    return response.collect(*archive)


def test_archive_wiring_and_two_orders(archive, rows):
    info, tape, signs = archive
    model = response.Response(rows)
    prob, keep, origins = audit.direct(*archive)
    np.testing.assert_array_equal(rows['start'], origins)
    np.testing.assert_array_equal(rows['answer'][:, 1], signs[1, rows['report'], rows['end']] > 0)
    x, y = clock.LOW, clock.LOW*clock.RHO
    np.testing.assert_allclose(prob[keep, 0], model.probability(x, y), rtol=0., atol=1.e-8)
    np.testing.assert_allclose(prob[keep, 1], bounds.separated(model, x, y), rtol=0., atol=1.e-8)
    np.testing.assert_allclose(prob[keep, 2], bounds.separated(model, 0., x), rtol=0., atol=1.e-8)
    n = info['passes']
    d = clock.design(info, tape['lo']-tape['hi'], signs[1])
    np.testing.assert_array_equal(d['age'] == 1, keep)
    np.testing.assert_allclose(prob[:, 1], abs(clock.amplitude(d, x, y))**2, rtol=0., atol=1.e-8)
    assert rows['report'].max() < n
    bad = signs.copy()
    bad[0, rows[0]['report'], rows[0]['end']] = 0
    with pytest.raises(ValueError, match='triggers'):
        response.collect(info, tape, bad)


def literal(row, x, y, kind):
    g = np.zeros((5, 5))
    g[:3, :3] = x*(np.eye(3)-clock.AXIS)
    g[3:, 3:] = y*np.eye(2)
    h = row['z']*ports.H[row['port']]
    if kind == 'joint':
        u = expm(1j*(h-g))
    elif kind == 'after':
        u = expm(-1j*g)@expm(1j*h)
    elif kind == 'split':
        u = expm(1j*h)@expm(-1j*g)
    else:
        raise ValueError(kind)
    return abs(row['view']@u@response.reader.RESET)**2


def test_against_five_level_exponential(rows):
    assert set(rows['port']) == {0, 1, 5}
    model = response.Response(rows)
    for x, y in [(-71., 1.), (0., -3.), (.42, 0.), (6.28, 12.), (90., -12.)]:
        for op in ('joint', 'after', 'split'):
            expected = [literal(row, x, y, op) for row in rows]
            if op == 'joint':
                actual = model.probability(x, y)
            else:
                a, b, c = model.components(op)
                actual = abs(a+b*np.exp(-1j*x)+c*np.exp(-1j*y))**2
            np.testing.assert_allclose(actual, expected, rtol=0., atol=1.e-11)
        # Commuting exposures retain the ordinary full-turn ambiguity.
        delta = model.probability(x, y)-model.probability(x+2*np.pi, y)
        assert np.max(abs(delta[model.free])) < 1.e-12
        if x == 0:
            assert np.max(abs(delta[model.coupled])) > .02


def test_tail_bound_and_tilt_intervals(rows):
    data = rows.copy()
    data['z'] = np.linspace(-19., 19., len(rows))
    data['z'][::11] = 0.
    model = response.Response(data)
    a, b, c = model.components('fast')
    z = abs(model.z)*model.coupled
    for rate in local.RATES:
        lower, upper = local.fast_band(model, rate)
        for x, y in product([rate, -rate, 1.01*rate, -123., 1.e4], [-2., 0., 1.]):
            p = model.probability(x, y)
            assert np.all((lower <= p+1.e-9) & (p <= upper+1.e-9))
            approx = abs(a+b*np.exp(-1j*x)+c*np.exp(-1j*y))**2
            assert np.all(abs(p-approx) <= np.sqrt(.24)*z*(2+z)/abs(x)+1.e-9)
    with pytest.raises(ValueError):
        local.fast_band(model, 0.)


def test_segment_and_separated_support(rows):
    model = response.Response(rows)
    target = model.probability(.5, 1.3)
    for left, width in [(-5., .5), (0., .1), (.5, .01), (6.5, .1)]:
        probe = [bounds.family(model, left+t*width) for t in (0., .5, 1.)]
        draws = np.column_stack([model.probability(x, y) for x, y in
                                  product(np.linspace(left, left+width, 7), [-1., 0., 2.])])
        upper = bounds.margin(target, draws, *probe, width)
        assert upper.max() <= 0
    for kind in ('split', 'after', 'fast'):
        a, b, c = model.components(kind)
        draws = np.column_stack([abs(a+b*np.exp(-1j*x)+c*np.exp(-1j*y))**2
                                 for x, y in product([0., .5, 1.], [1., 3., 4.])])
        check = bounds.periodic(model, target, draws, kind)
        assert max(check['margin']) <= 0


def test_least_favourable_independent_signs():
    # Verify the expectation by enumerating every observed sign vector.
    p = np.array([.01, .5, .75, .3])
    lo = np.array([.1, 0., .3, .7])
    hi = np.array([.3, .5, .6, .9])
    outcomes = np.array(list(product([0, 1], repeat=4)))
    score = local.score(p, (lo, hi), outcomes.T)
    for q in product(*zip(lo, hi, strict=True)):
        probability = np.prod(np.where(outcomes, q, 1-np.array(q)), axis=1)
        assert probability@np.exp(score['log_evidence']) <= 1.+1.e-12
    assert bounds.ranges([(0., .5), (.5, 1.), (1.5, 2.)]) == [[0., 1.], [1.5, 2.]]
