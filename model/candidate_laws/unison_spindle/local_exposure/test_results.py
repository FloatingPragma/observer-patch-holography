"""Cross-check the archive, the preselected tests and the reported readings."""

import json
from math import isclose, log

import pytest
from scipy.stats import chi2

from .. import trial_booking
from ..registration import predict
from . import exposure, panel, ratio, stations


@pytest.fixture(scope="module")
def record():
    return json.loads((panel.HERE/'results.json').read_bytes())


def contains(cover, value):
    return any(a <= value and (b is None or value <= b) for a, b in cover)


def test_seals_and_validation(record):
    pins = panel.pins()
    assert len(set(pins.values())) == len(panel.KEYS) == len(record['passes']) == 128
    assert record['receivers'] == [0, 319]
    assert record['manifests'] == panel.digest(list(pins.values()))
    assert record['kernel'] == panel.standalone.KERNEL and record['plan'] == panel.PLAN
    assert record['calibration'] == trial_booking.digest(predict.HERE/'learned.json')
    assert len(record['homes']) == len(set(record['homes'])) == 48
    assert list(record['checked']) == list(panel.KEYS[::16])
    for entry in record['checked'].values():
        assert 0 <= entry['field'] < 1.e-10 and 0 <= entry['phases'] < 1.e-7


@pytest.mark.parametrize('code', stations.DESIGNS)
def test_instruments_and_splits(record, code):
    group = record[code]
    lengths = stations.DESIGNS[code]
    assert group['starts'] == {'4-16': 120, '2-8': 128}[code]
    assert group['starts'] == sum(t >= sum(lengths)+3 for t in record['passes'])
    size = group['stations']
    assert size == group['starts']*len(record['homes'])
    powers = set(map(str, ratio.POWERS))
    nfixed = nrange = nsign = 0
    for order in stations.ORDERS:
        equal = order == 'equal'
        spans = stations.intervals(*lengths, order)
        for i, (a, b) in enumerate(spans):
            h = group['hands'][order+('-S' if i else '-L')]
            assert 0 <= h['moved'] <= h['signs'] <= h['covered'] <= h['openings']
            assert h['uncovered']+h['covered'] == h['openings'] == size*(b-a)
            tests = {k for k, v in h.items() if isinstance(v, dict)}
            assert tests == ({'stop'} if equal or i else powers | {'stop'})
            for k in tests:
                assert len(h[k]['log']) == 2
                assert h[k]['reject'] == [x >= log(10000.) for x in h[k]['log']]
                nsign += 2
        for meter, v in group['meters'][order].items():
            if not equal:
                assert contains(v['cover'], 4)
                nrange += 1
            targets = set() if meter.startswith('fixed') else {'0'} if equal else powers
            assert set(v)-{'cover'} == targets
            for power in targets:
                score = v[power]
                assert score['reject'] == (score['log_e'] > log(10000.)+ratio.PAD)
                assert 0 <= score['positive']+score['ties'] <= size
                if equal or power == '1':
                    assert not score['reject']
                nfixed += 1
        for c in group['checks'][order].values():
            assert c['df'] == 6*size
            p = 2*min(chi2.sf(c['total'], c['df']), chi2.cdf(c['total'], c['df']))
            assert isclose(c['p'], p, rel_tol=1.e-8, abs_tol=1.e-12)
            assert c['reject'] == (p < .0001)
    assert (nfixed, nrange, nsign) == (52, 12, 36)


@pytest.mark.parametrize('code', stations.DESIGNS)
def test_readers_without_counts(record, code):
    group = record[code]
    for order in stations.ORDERS:
        spans = sorted(stations.intervals(*stations.DESIGNS[code], order))
        a, b = [v-u for u, v in spans]
        labels = {q+'-'+i for q in ratio.AXES for i in ('open', 'close')}
        assert set(group['hidden'][order]) == labels
        for obs in group['hidden'][order].values():
            cover = obs['cover']
            assert contains(cover, a/b)
            if contains(cover, 1):
                assert obs['decision'] == 'unresolved'
            else:
                assert obs['log_equal'] > ratio.LIMIT
                assert obs['decision'] == ('earlier' if a > b else 'later')
        assert set(group['exposure'][order]) == {'open', 'close'}
        for series in group['exposure'][order].values():
            (lo1, hi1), = series[0]['cover']
            (lo2, hi2), = series[1]['cover']
            assert 0 < lo1 <= hi1 and 0 < lo2 <= hi2
            assert (hi1 < lo2) == (a < b)
            assert (hi2 < lo1) == (b < a)
            for n, reading in zip([a, b], series, strict=True):
                x, y = reading['impulse'], reading['force']
                size, noise = reading['pairs'], reading['bound']
                assert size == group['stations']
                assert contains(reading['cover'], n)
                assert (x-n*y)**2 <= exposure.Z**2*(6*size+n*n*noise)
                if x > 0 and y > 0:
                    assert isclose(reading['estimate'], x/y)
                else:
                    assert reading['estimate'] is None


def test_rejection_pattern(record):
    failed = []
    for code in stations.DESIGNS:
        group = record[code]
        for order, rows in group['meters'].items():
            for meter, tests in rows.items():
                for power, result in tests.items():
                    if power != 'cover':
                        assert result['ties'] == 0
                        if result['reject']:
                            failed.append((code, order, meter, power))
            assert all(not c['reject'] for c in group['checks'][order].values())
            assert all(v['decision'] == 'unresolved'
                       for v in group['hidden'][order].values())
        for h in group['hands'].values():
            for name, result in h.items():
                if isinstance(result, dict):
                    assert result['reject'] == [name != '1']*2
    assert failed == [('4-16', 'first', 'bisector-close', '-1'),
                      ('4-16', 'last', 'bisector-open', '-1')]


def test_bounded_calibration(record):
    successes = []
    for error in (0., .01, .02, .05, .1):
        ordered = 0
        for code in stations.DESIGNS:
            for order, rows in record[code]['exposure'].items():
                for series in rows.values():
                    pieces = [exposure.sensitivity(row, error) for row in series]
                    (lo, hi), (lower, upper) = [span[0] for span in pieces]
                    assert 0 <= lo < hi and 0 <= lower < upper
                    if hi < lower or upper < lo:
                        assert order == ('first' if hi < lower else 'last')
                        ordered += 1
        successes.append(ordered)
    assert successes == [8, 8, 7, 4, 0]
