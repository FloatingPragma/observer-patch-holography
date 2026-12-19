"""Falsification controls for visibility, sign selection and nuisance sources."""
import math

import numpy as np
import pytest

from ...chime import sphere
from ...unison.candidate import appointments
from ..registration import local_turn
from ..reunion_clocks import fresh as prior
from . import blind, detector, fresh, reader, study, unsigned
from .test_tracks import result


def test_decision_has_no_target_direction():
    assert blind.resolution([.1, None, .1]) is None
    with pytest.raises(ValueError):
        blind.resolution([.1, .2, float('nan')])
    select, bound = blind.resolution([blind.LIMIT]*3)
    assert select and bound == pytest.approx(1/16)
    select, bound = blind.resolution([.5, blind.LIMIT, blind.LIMIT])
    assert not select and bound == pytest.approx(1/16)
    with pytest.raises(ValueError):
        blind.decide([], 1)
    for sign in (-1, 1):
        observations = [dict(q=[sign*.8, sign*1.1], se=.3)]*3
        decision = blind.decide(observations, 12)
        assert decision['call'] == sign
        assert decision['paired'] <= .001 < decision['individual']
        assert blind.decide(observations, 100000) is None
        assert blind.decide(observations[:2]+[dict(q=[-.8, .8], se=.1)], 2) is None
    assert blind.analyze([])['tests'] == 0


def test_complement_preserves_unsigned_records_through_the_actual_stop():
    _, info, tape, _, _ = next(row for row in study.source() if row[0] == 'L2-111093')
    visits, order, ids, _, _ = appointments(info)
    layers = sphere._layers(order, visits, True)
    loads = 2-np.asarray(info['initial_loads'], dtype=np.uint8)
    links = np.asarray(info['neighbors']).T
    bound = sphere._flood(info['neighbors'])['latest_seal_version']
    actual = sphere._codes(info).reshape(320, -1, 3)
    for t, (a, b) in enumerate(zip(tape['lo'], tape['hi'], strict=True)):
        assert sphere._consent(loads, links, bound) == 3
        assert np.all(a != b)
        mirrored = sphere._pass(loads, layers, (a[ids] < b[ids]).astype(np.uint8))
        # Complement every one of the four base-three digits of the receipt.
        np.testing.assert_array_equal(mirrored, 80-actual[:, t])
    assert sphere._consent(loads, links, bound) != 3
    np.testing.assert_array_equal(loads, 2-np.asarray(info['final_loads']))


def test_unsigned_route_preserves_encounter_and_ignores_all_input_signs():
    record = next(row for row in study.source() if row[0] == 'L2-111093')
    panel = reader.panel(record, unsigned_control=True)
    answer = blind.analyze([panel], meters=('unsigned',))['unsigned']
    assert answer['calls'][0]['home'] == 31
    assert answer['calls'][0]['call'] == -1
    assert answer['clocks']['vacancy']['arrivals'] == 42
    for row in panel[1]:
        row['sign'] *= -1
    changed = blind.analyze([panel], meters=('unsigned',))['unsigned']
    assert changed['disagreements'] == len(answer['calls'])
    assert changed['clocks'] == answer['clocks']


def test_unsigned_fit_freezes_no_background():
    rng = np.random.default_rng(59)
    design = rng.normal(size=(11, 6, 8))
    design[:, 3] = design[:, 0]
    design[:, 1] = 0.
    weights = rng.normal(size=(6, 2))
    offsets = rng.normal(size=(8, 2))
    y = np.einsum('tni,nc->tic', design, weights)+offsets
    for i in (0, 1, 3):
        assert unsigned.fit(design, i, y) is None
    for i in (2, 4, 5):
        row = unsigned.fit(design, i, y)
        np.testing.assert_allclose(row['q'], weights[i], atol=1.e-10)
        pair = unsigned.fit(design, i, -y)
        np.testing.assert_allclose(pair['q'], -weights[i], atol=1.e-10)
        assert pair['se'] == row['se']


def test_all_observations_and_failed_calls_accounted_for():
    assert fresh.BLIND == [f'L2-{1282093+1000*i}' for i in range(96)]
    assert not set(fresh.BLIND).intersection(prior.KEYS+local_turn.KEYS+fresh.KEYS)
    diagnostic, earlier, new = map(result, ('diagnostic', 'repeat', 'blind'))
    assert diagnostic['manifests'] == earlier['manifests']
    assert new['starts'] == 96
    for data, source, instruments in [(diagnostic['field'], earlier, detector.NAMES),
                                      (new['field'], new, detector.NAMES),
                                      (new['control'], new, ('unsigned',))]:
        assert data['cutoff'] == pytest.approx(math.log(6000))
        assert data['tests'] == 2*sum(data[k]['selected'] for k in instruments)
        for name in instruments:
            record = data[name]
            assert record['missing']+record['too_noisy']+record['selected'] == source['cohort']
            assert record['selected_upper'] <= record['expected_upper']
            calls = record['calls']
            assert len(calls)+record['uncalled'] == record['selected']
            assert record['separate'] == sum(r['individual'] <= .001 for r in calls)
            assert record['disagreements'] == sum(r['transaction'] != r['call'] for r in calls)
            assert sum(record['endings'].values()) == len(calls)
            if 'clocks' in record:
                assert record['clocks']['joint']['tracks'] == len(calls)
            for r in calls:
                assert max(t['se'] for t in r['readings']) <= data['limit']
                calculated = blind.decide(r['readings'], data['tests'])
                for k, v in calculated.items():
                    assert r[k] == pytest.approx(v)
                # Independent half tails from the unrounded channel estimates.
                a, b = r['readings'][1:]
                sign = r['call']
                paired = max(math.erfc(sign*sum(t['q'])/(2*t['se'])) for t in (a, b))
                individual = max(math.erfc(sign*q/(math.sqrt(2)*t['se']))
                                 for t in (a, b) for q in t['q'])
                assert r['paired'] == pytest.approx(data['tests']*paired/2, abs=1.e-15)
                assert r['individual'] == pytest.approx(data['tests']*individual/2, abs=1.e-15)
                if name == 'complete' and r['transaction'] == r['call']:
                    assert [r['key'], r['home'], r['transaction'], r['end'], r['reason']] in [
                        t[:-1] for t in source['complete']['tracks']]
