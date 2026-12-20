"""Cross-check the winding tests without consulting the test preparations."""

from itertools import product
import json

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.chime import ports
from model.candidate_laws.unison_spindle import clock
from model.candidate_laws.unison_spindle.joint_contact import (
    audit, bounds, field, local, panel, response, seals, station, study, window,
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
        np.testing.assert_allclose((lower, upper), audit.rotated_band(data, rate),
                                   rtol=0., atol=1.e-12)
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


def test_fixed_ratio_split(rows):
    # Compare literal products with the generator. Shift BOTH frequencies.
    from decimal import Decimal, localcontext

    x = clock.LOW
    g = np.zeros((5, 5))
    g[:3, :3] = np.eye(3)-clock.AXIS
    g[3:, 3:] = np.eye(2)*clock.RHO
    for port in np.unique(rows['port']):
        sample = rows[rows['port'] == port]
        row = sample[abs(sample['z']).argmax()]
        h = row['z']*ports.H[port]
        for n in (8, 34, 144):
            u = np.linalg.matrix_power(expm(1j*h/n)@expm(-1j*(x/n+2*np.pi)*g), n)
            target = expm(1j*(h-x*g))
            assert np.linalg.norm(u-target, ord=2) <= (np.pi*abs(row['z'])/24+2*np.pi)/n
    result = study.ambiguity([dict(openings=1400000, port_bound=6),
                              dict(openings=31011, port_bound=4)])
    n = result['extra_turns']
    assert 1000*result['tv_numerator'] < result['tv_denominator'] == 84*n
    with localcontext() as ctx:
        ctx.prec = 60
        turns = n*(3+Decimal(5).sqrt())/2
        assert n*abs(turns-round(turns)) < 1


def test_identical_arms_and_strict_stopping(rows):
    checks = study.compare(rows)
    for check in checks['tests'].values():
        np.testing.assert_allclose(check['margin'], check['margin'][0])
    answers = list(checks['answers'].values())
    assert all(a['inside'] == answers[0]['inside'] for a in answers)
    allowed = np.ones(3, bool)
    for row in local.measure(rows):
        np.testing.assert_allclose(row['log_evidence'], row['log_evidence'][0])
        allowed &= np.exp(row['log_evidence']) > 1000
        np.testing.assert_array_equal(row['excludes'], allowed)


def test_field_with_other_endpoint_and_dense_ring_matrix(archive, rows):
    from model.candidate_laws.chime import sphere

    info, tape, signs = archive
    values = field.contacts(info, tape, rows)
    # The field uses no signs, and duplicate appearances do not add measurements.
    opposed = response.collect(info, tape, -signs[:1])
    np.testing.assert_allclose(field.contacts(info, tape, np.repeat(opposed, 2)), values)
    grid = response.reader.layout(info)
    words = sphere._codes(info).reshape(grid.n, -1, 3).astype(int)
    edge = {int(home): e for e, pair in enumerate(grid.pair)
            for k, home in enumerate(pair) if grid.slot[e, k] == 0}
    t, e = np.unique([(row['report'], edge[row['start']]) for row in rows], axis=0).T
    assert len(e) == values[0]
    B = np.zeros((len(grid.pair), grid.corners))
    for corner, ids, backward in grid.rings:
        B[ids, corner[:, None]] = np.where(backward, -2., 2.)/ids.shape[1]
    code = words[grid.pair[e, 1], t, grid.slot[e, 1]]
    x = code//27-code//3 % 3+(tape['lo'][t, e]+tape['hi'][t, e])/2-tape['close'][t, e]
    rate = tape['rate'][t]
    y = (B[e]*(.4*rate[:, :, 1]-.6*rate[:, :, 3])).sum(axis=1)
    G = (39/25)*(B[e]@B[e].T)*(t[:, None] == t)
    assert np.any(G-np.diag(np.diag(G)))
    for v in (0., .2, .5, .9, 1.):
        w = (1-v)*y+v*G@x/6
        score = w@((1-v)*x-v*y)
        variance = (1-v)**2*6*(w@w)+v*v*(w@G@w)
        np.testing.assert_allclose(np.polynomial.polynomial.polyval(v, values[1:4]),
                                   score, rtol=1.e-11, atol=1.e-11)
        np.testing.assert_allclose(np.polynomial.polynomial.polyval(v, values[4:]),
                                   variance, rtol=1.e-11, atol=1.e-11)


def test_field_weak_signal_and_transfer(rows):
    weak = field.estimate(np.zeros(9))
    assert weak['gain'] is None and weak['cover'] == [[0., None]]
    hand = dict(inside=[[.4, .6]], outside=False)
    phase = dict(answers=dict(joint=hand))
    assert field.quotient(hand, weak) is None
    failed = field.transfer(rows, [np.zeros(9)], weak, phase)
    assert not failed['compatible']
    # The positive root in v is 1/3, hence b=1/2.
    strong = np.array([300., 200., -600., 0., 10., 0., 0., 0., 0.])
    trained = field.estimate(strong)
    measured = field.transfer(rows, [strong], trained, phase)
    assert abs(trained['gain']-.5) < 1.e-12
    a, b = trained['cover'][0]
    assert 0 < a < .5 < b < 1
    np.testing.assert_allclose(measured['angle_per_gain'], [[.4/b, .6/a]])
    np.testing.assert_allclose(measured['predictions'], bounds.calibration()['spindle'])
    assert field.quotient(dict(hand, outside=True), trained) is None


def test_activity_requires_motion_on_the_same_sign(rows):
    model = response.Response(rows)
    for tied in (True, False):
        lower, upper = window.stopped(model, tied)
        for x in np.linspace(-window.SLOW, window.SLOW, 73):
            for y in ([clock.RHO*x] if tied else [-.4, .1, 1., 3., 12.]):
                p = model.probability(x, y)
                assert np.all((lower <= p+1.e-12) & (p <= upper+1.e-12))
        # At x=0 allow the extreme interference phases on every sign.
        if not tied:
            t, c = abs(model.triplet(0.)), abs(model.high)
            assert np.all(lower <= (t-c)**2+1.e-12)
            assert np.all(upper >= (t+c)**2-1.e-12)
    result = window.measure(rows, np.arange(len(rows)))
    for law in panel.ARMS:
        assert result['free'][law]['settlements'] == result['free'][law]['signs']


def test_omissions_are_simultaneous():
    # An adversary can spend its exceptions on positive gains, even within
    # one address. Check every possible exception set against all bounds.
    gains = np.array([3., 3., -2., 4., 1., 1., 4., 1.])
    home = np.array([0, 0, 0, 1, 2, 1, 2, 2])
    booking = np.array([0, 0, 0, 0, 1, 1, 1, 1])
    counts = window.lower(gains, home, booking)
    assert (counts['signs'], counts['sources'], counts['settlements']) == (2, 2, 1)
    for omission in product([True, False], repeat=len(gains)):
        bad = np.array(omission)
        if gains[~bad].sum() <= window.LIMIT:
            assert counts['signs'] <= bad.sum()
            assert counts['sources'] <= len(set(home[bad]))
            assert counts['settlements'] <= len(set(booking[bad]))
    assert window.omit(window.LIMIT, np.array([window.LIMIT])) == 0


def test_wrong_panel_rejected_before_field_calibration(tmp_path):
    path = tmp_path/'study.json'
    for key in ('kernel', 'calibration_sha256', 'arms'):
        header = dict(kernel=panel.KERNEL, calibration_sha256=study.booking.digest(bounds.LEARNED),
                      arms=panel.ARMS)
        header[key] = 'other instrument'
        path.write_text(json.dumps(header), encoding='utf8')
        with pytest.raises(ValueError, match='incompatible clock study'):
            field.run(tmp_path, tmp_path, path, 1)


def test_wrong_delivery_rejected_before_extraction():
    root = panel.HERE.parent
    key = 'L1-6092'
    entry = json.loads((root/'manifest.json').read_bytes())[key]
    entry['receipts'][0]['receiver'] = 1
    with pytest.raises(ValueError, match='unmatched receivers'):
        study.read(root/'records'/key, entry, 1)
    entry['files']['pass.npz'] = 'another record'
    with pytest.raises(ValueError, match='different record files'):
        study.read(root/'records'/key, entry, 1)


def test_delivery_bound_covers_every_private_read():
    lo = np.array([[-7., 8., 0.], [1., -2., 3.]])
    tape = dict(lo=lo, hi=-lo)
    books = np.array([[0, -1], [1, 0], [1, 0], [0, -1]])
    seal = np.array([3, 4])
    counts = seals.count(tape, seal, books, 2)
    assert counts == dict(openings=4, delivery=3, port_bound=6)
    result = seals.bound([counts, dict(openings=80, delivery=12, port_bound=5)])
    assert result['openings'] == 99 and result['delivery'] == 15
    turns = result['extra_turns']
    worst = (84*np.pi*6/24 + 99*2*np.pi)/turns
    assert worst < result['tv_numerator']/result['tv_denominator'] < .001
    books[2, 1] = -1
    with pytest.raises(AssertionError):
        seals.count(tape, seal, books, 2)


def test_stationary_contacts_exhausted():
    # Every three-slot report and its two reply choices at each slot.
    # This includes counterfactual tuples, independent of any law output.
    cases = []
    resident = []
    for initial in range(3):
        for peers in product(range(3), repeat=3):
            for choices in product((0, 1), repeat=3):
                a, crossed, row = initial, False, []
                for b, bit in zip(peers, choices, strict=True):
                    x = (a+b)//2 + (a+b)%2*bit
                    y = a+b-x
                    if a != x and a == y:
                        crossed = True
                    row.append(27*a+9*b+3*x+y)
                    a = x
                cases.append(row)
                resident.append(not crossed and a != initial)
    _, stayed, _, _ = station.classify(np.array(cases)[:, None, :])
    np.testing.assert_array_equal(stayed[:, 0], resident)
    assert stayed.any()


def test_stationary_budget_and_an_exchange_control():
    # 0 meets 2, then a later 1 meets 2 and takes the double, then 2 meets 0.
    # No second strict hit is possible until the odd exchange in the middle.
    words = np.array([[[22, 40, 40], [52, 80, 80], [58, 40, 40]]])
    fired, stayed, fresh, strict = station.classify(words)
    assert fired.all() and strict == 2
    assert stayed.tolist() == fresh.tolist() == [[True, False, True]]
    with pytest.raises(ValueError, match='broken home history'):
        station.classify(words[:, ::2])


def test_stationary_cross_check_from_peer(archive):
    from model.candidate_laws.chime import sphere

    info, _, signs = archive
    grid = response.reader.layout(info)
    words = sphere._codes(info).astype(int).reshape(grid.n, -1, 3)
    fired, stayed, fresh, endpoints = station.classify(words)
    received = np.zeros_like(fired)
    moved = np.zeros_like(fired)
    for (a, b), (u, v) in zip(grid.pair, grid.slot, strict=True):
        for i, peer, slot in ((a, b, v), (b, a, u)):
            x = words[peer, :, slot]
            received[i] |= x%3 != x//9 % 3
            moved[i] |= (x%3 == x//27) & (x%3 != x//9 % 3)
    np.testing.assert_array_equal(received, signs[0].T != 0)
    np.testing.assert_array_equal(stayed, received & ~moved)
    np.testing.assert_array_equal(fresh[:, 1:], stayed[:, 1:] & received[:, :-1])
    assert stayed.sum() <= endpoints == 2*info['strict_repairs']
