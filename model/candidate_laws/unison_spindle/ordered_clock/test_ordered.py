"""Check interval containment, order, and the statistical lower limits."""

from itertools import product

import numpy as np
import pytest
from scipy.sparse import csr_matrix
from scipy.stats import binom

from model.candidate_laws.unison_spindle.ordered_clock import bounds, order


def test_overlapping_hands_do_not_add():
    # 0 -> 1 -> 2 -> 4 -> 6 -> 7. A second branch has 0 -> 3 -> 5 -> 7.
    edges = [(0, 1), (1, 2), (2, 4), (4, 6), (6, 7), (0, 3), (3, 5), (5, 7)]
    graph = csr_matrix((np.ones(len(edges)), tuple(zip(*edges))), shape=(8, 8))
    # Hand 1 begins at the exact reset of hand 0. Hand 2 overlaps both.
    panel = order.Panel(None, None, None, None, 0., graph, dict(start=0, end=7, mid=4),
                        np.array([1, 2, 1, 3, -1]), np.array([2, 6, 4, 5, 6]))
    ids = panel.eligible('start', 'end')
    np.testing.assert_array_equal(ids, [0, 1, 2, 3])
    np.testing.assert_array_equal(panel.eligible('start', 'mid'), [0, 2])
    assert panel.chain(ids, [2, 3, 4, 4, 8]) == (5, (0, 1))
    assert panel.chain(ids, [2, 1, 4, 4, 8]) == (4, (3,))
    with pytest.raises(ValueError, match='unordered'):
        panel.eligible('end', 'start')


def test_directed_single_sign_coverage():
    for n, q in product([12, 96, 288], [.01, .5, .82]):
        for predict in [q/2, (1+q)/2]:
            ans = np.array([bounds.single(k, n, predict, q) for k in range(n+1)])
            assert np.all(ans >= 0)
            for p in [.01, .4, q, .99]:
                err = ans > abs(order.angle(p)-order.angle(q))+1.e-10
                assert binom.pmf(np.arange(n+1)[err], n, p).sum() <= bounds.RISK+1.e-10


def test_tangent_bounds_the_likelihood_on_the_whole_angular_interval():
    n = 48
    theta = np.linspace(.00001, np.pi/2-.00001, 2001)
    for count, q, penalty in product([0, 1, 17, 47, 48], [0., .1, .9, 1.], [.01, 50., 1.e5]):
        origin = np.array([order.angle(q)])
        vals = 2*count*np.log(np.sin(theta))+2*(n-count)*np.log(np.cos(theta))
        best = (vals-penalty*abs(theta-origin)).max()
        upper = bounds.support(np.array([count]), n, origin, penalty)
        assert upper >= best-1.e-8
        assert np.isfinite(upper)


def test_dual_lower_bound_and_feasible_upper_bound_agree():
    # Independently solve the primal by a constrained optimization.
    from scipy.optimize import minimize
    n = 192
    k = np.array([141, 2, 26, 56, 121])
    prior = np.array([.56, .04, .09, .43, .47])
    q = np.array([.01, .53, .88, .04, .35])
    actual = bounds.lower(k, n, prior, q)
    limit = bounds.log_likelihood(k, n, prior)+np.log(bounds.RISK)
    def margin(x):
        return bounds.log_likelihood(k, n, np.sin(x)**2)-limit
    fit = minimize(lambda x: sum(abs(x-order.angle(q))), order.angle(k/n),
                   constraints=[dict(type='ineq', fun=margin)], method='SLSQP',
                   bounds=[(0., np.pi/2)]*len(k), options={'ftol': 1.e-9})
    assert fit.success and margin(fit.x) >= -1.e-7
    assert 0. < actual <= fit.fun < actual+1.e-5
    assert bounds.lower(k, n, prior, k/n) == 0.
    with pytest.raises(ValueError):
        bounds.lower(k, n, prior[:-1], q)


def test_exhaustive_joint_coverage():
    # Under every independent Bernoulli response on the small grid, even
    # allowing the probability of the two signs to differ.
    n = 7
    q = np.array([.14, .92])
    reference = np.array([.98, .01])
    counts = np.array(list(product(range(n+1), repeat=2)))
    lower = np.array([bounds.lower(k, n, reference, q) for k in counts])
    assert lower.max() > .2
    for p in product([0., .14, .5, .92, 1.], repeat=2):
        law = binom.pmf(counts, n, np.array(p)).prod(axis=1)
        missed = lower > sum(abs(order.angle(p)-order.angle(q)))+1.e-10
        assert law[missed].sum() <= bounds.RISK+1.e-12


def audited_table():
    import csv
    import json
    from model.candidate_laws.unison_spindle.ordered_clock import panel
    with (panel.HERE/'signs.csv').open(encoding='utf8', newline='') as stream:
        table = list(csv.DictReader(stream))
    data = json.loads((panel.HERE/'results.json').read_bytes())
    return data, table


def test_independent_appointment_and_draw_audit():
    # Rebuild settings for verification only. The reader takes its
    # actual inputs from both deliveries and never receives a seed.
    import base64
    import hashlib
    import zlib
    from model.candidate_laws.unison_spindle.contact_echo import test_crossed
    from model.candidate_laws.unison_spindle.ordered_clock import study
    data, table = audited_table()
    info, transcripts = test_crossed.replay()
    raw = transcripts[data['pattern']].tobytes()
    info.update(records=base64.b64encode(zlib.compress(raw)).decode(),
                records_sha256=hashlib.sha256(raw).hexdigest(), passes=91)
    rng = np.random.default_rng(4286093)
    rng.integers(7, size=320)
    rng.permutation(320)
    pairs = []
    for _ in range(48):
        pairs.append(np.sqrt(6)*rng.normal(size=(2, 480)))
        rng.normal(size=648)
        rng.normal(size=480)
    a, b = np.stack(pairs, axis=1)
    model = order.prepare(info, dict(lo=a, hi=b))
    chains = order.choose(model)
    for name, row in chains.items():
        ref = data['chains'][name]
        assert row['eligible'] == ref['eligible']
        for arm in order.ARMS:
            assert row[arm]['ids'] == ref[arm]['ids']
            assert row[arm]['predicted'] == pytest.approx(ref[arm]['predicted'], abs=1.e-8)
    ids = list(map(int, data['signs']))
    for j in ids:
        sign = data['signs'][str(j)]
        assert sign['events'] == model.labels(j)
        np.testing.assert_allclose(sign['probabilities'], model.probability[j], atol=1.e-8, rtol=0.)
    assert len({(entry['arm'], entry['index']) for entry in table}) == len(table) == 624
    for entry in table:
        stream = study.STREAMS[entry['arm']]+int(entry['index'])
        noise = np.random.default_rng([4286093, stream]).random(max(ids)+1)
        column = ('stopped', 'spindle', 'loom').index(entry['arm'])
        expected = noise[ids] < model.probability[ids, column]
        np.testing.assert_array_equal(expected, [int(entry[str(j)]) for j in ids])
    verify_extent(model, data)


def verify_extent(model, data):
    import csv
    import json
    from model.candidate_laws.unison_spindle.ordered_clock import extent, panel, study
    from model.candidate_laws.unison_spindle import trial_booking as booking
    result = json.loads((panel.HERE/'extent.json').read_bytes())
    digest = booking.digest(panel.HERE/'results.json')
    assert result['results_sha256'] == digest
    with (panel.HERE/'counts.csv').open(encoding='utf8', newline='') as stream:
        counts = list(csv.DictReader(stream))
    model.markers['B38'] = model.markers['B37']+800
    ids = model.eligible('A22', 'A41')
    np.testing.assert_array_equal([int(c['id']) for c in counts], ids)
    assert len(ids) == result['hands'] == 159
    assert result['per_sign'] == .01/318
    (single,) = model.eligible('B37', 'A41')
    assert single == result['single'] == 1568
    for a, b in [('B37', 'B38'), ('B38', 'A41')]:
        assert model.eligible(a, b).size == 0
    for i, row in zip(ids, counts, strict=True):
        assert [int(row[k]) for k in ('home', 'reset', 'destination', 'read')] == model.labels(i)
    for j, arm in enumerate(order.ARMS, 1):
        p = model.probability[:, j]
        expected = np.zeros(len(p), int)
        for i in panel.FRESH:
            rng = np.random.default_rng([4286093, study.STREAMS[arm]+i])
            expected += rng.random(len(p)) < p
        np.testing.assert_array_equal([int(c[arm+'_positive']) for c in counts], expected[ids])
        # Re-evaluate the exact tails and every stored upper limit.
        for idx, row in zip(ids, counts, strict=True):
            assert float(row['stopped']) == pytest.approx(model.probability[idx, 0], abs=1.e-8)
            assert float(row[arm+'_mean']) == pytest.approx(p[idx], abs=1.e-8)
        comparison = extent.extent(model, ids, expected, result['per_sign'], j)
        assert comparison['upper'] == pytest.approx(result[arm]['upper'], abs=1.e-7)
        assert comparison['outside'] == result[arm]['outside']
        for key in data['chains']:
            assert result[arm]['upper'][key] >= data['samples']['fresh_'+arm][key]['lower']


def test_chain_statistics_from_delivered_counts():
    data, table = audited_table()
    for sample, results in data['samples'].items():
        arm = sample.split('_')[-1]
        forecast = 'loom' if arm == 'loom' else 'spindle'
        indices = {'archive': range(192), 'fresh': range(192, 288),
                   'combined': range(288), 'stopped': range(192, 240)}[sample.split('_')[0]]
        rows = [r for r in table if r['arm'] == arm and int(r['index']) in indices]
        assert [int(r['index']) for r in rows] == list(indices)
        for key, result in results.items():
            ids = data['chains'][key][forecast]['ids']
            k = np.array([sum(int(r[str(i)]) for r in rows) for i in ids])
            prob = np.array([data['signs'][str(i)]['probabilities'] for i in ids])
            computed = bounds.assess(k, len(rows), prob[:, 1 if forecast == 'spindle' else 2],
                                     prob[:, 0])
            assert result == pytest.approx(computed, abs=1.e-9)
            if sample == 'stopped':
                assert result['lower'] == 0.
