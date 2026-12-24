"""Cross-check counterfactual offers, paths, the common records and their size."""
import json
from math import sin
import numpy as np
import pytest
from scipy.stats import chi2, poisson

from ..chime import sphere
from ..unison.candidate import appointments
from . import phase_copies as copies, phase_radius as radius, phase_choice as choice
from . import phase_records as records, phase_brightness as power
from .latency import packet


def saved(name):
    return json.loads((records.HERE/f'phase_{name}.json').read_bytes())


def test_weights():
    # Relabelling any surviving word as the actual one has mean factor one.
    scores = np.random.default_rng(909).normal(size=(37,4))*100
    factors = np.exp([choice.factors(np.roll(scores, i, axis=0)) for i in range(len(scores))])
    np.testing.assert_allclose(factors.mean(0), 1., atol=1.e-13)
    # Re-read all words and both independent comparison streams.
    check = saved('choice')
    for level in [1,2]:
        for seed in choice.SEEDS:
            rows = [r for d in records.group(level) for r in choice.run(d, seed)]
            stored = check[f'L{level}-{seed}']
            assert [r['valid'] for r in rows] == stored['retained']
            for k, table in choice.panels(rows).items():
                for tag, v in table.items():
                    assert v['log_e'] == pytest.approx(stored['panels'][k][tag]['log_e'], abs=1.e-7)
    all_rows = check['L2-8281']['panels']['all']
    assert all_rows['both']['log_e'] > 35
    assert all_rows['before']['log_e'] < 1
    assert all_rows['home']['log_e'] < 1


def test_coverage_and_histories():
    results = saved('copies')
    for level in [1,2]:
        for d in records.group(level):
            info, tape, *_ = packet(d.key)
            owners, _ = copies.holders(d.mesh)
            assert copies.audit(d.mesh)['minimum'] >= 1
            for f, row in enumerate(owners):
                assert list(np.flatnonzero(row)) == [i for i,h in enumerate(info['faces']) if f in h]
            # Independent forward propagation by the earliest legal order.
            visits, order, index, *_ = appointments(info)
            sources = [{i} for i in range(d.mesh.n)]
            for i,j in order:
                sources[i] = sources[j] = sources[i] | sources[j]
            touch = np.zeros((d.mesh.n, d.mesh.n), bool)
            for labels in sources:
                touch[np.ix_(list(labels),list(labels))] = True
            assert np.array_equal(copies.overlaps(d.mesh), touch)
            labels, odd = copies.eligible(d, 13)
            c = sphere._codes(info).reshape(d.mesh.n,len(d.stock),3)
            x = c[d.mesh.pair[:,0],:,d.mesh.slot[:,0]].T.astype(int)
            assert np.array_equal(odd, (x//27+x//9%3)%2 == 1)
            for t in range(len(d.stock)):
                assert np.array_equal(labels[t], odd[1:max(1,t-12)].any(0))
            for repeat in (False,True):
                tag = 'again' if repeat else 'full'
                _, events = copies.run(d, choice.SEEDS[0], repeat)
                if events:
                    assert events == results[f'L{level}-{tag}']['records'][d.key]['events']
                for t, vacancy, double, _, _ in events:
                    q = d.stock[t-1]
                    assert q[vacancy] == 0 and q[double] == 2
                    assert not touch[vacancy,q==2].any() and not touch[double,q==0].any()
            # Reproduce the actual gains and one alternative, including a terminal case.
            for t in (0, len(d.stock)-1):
                words = np.stack([d.offers[t], ~d.offers[t]])
                loads, gain = choice.allocate(d.mesh,d.stock[t],words)
                for row, W in enumerate(words):
                    init = d.stock[t].copy()
                    code = sphere._pass(init,sphere._layers(order,visits,False),W[index].astype(int))
                    v = code[d.mesh.pair[:,0],d.mesh.slot[:,0]]
                    assert np.array_equal(v.astype(int)//3%3-v.astype(int)//27,gain[row])
                    assert np.array_equal(init,loads[row])


def test_radius_bounds():
    receipt = saved('radius')
    rerun = radius.run()
    for tag, test in receipt['tests'].items():
        for method, stats in test['summary'].items():
            assert stats['log_e'] == pytest.approx(rerun['tests'][tag]['summary'][method]['log_e'], abs=1.e-7)
    assert receipt['tests']['repeated-8281']['summary']['both']['log_e'] > 14
    assert receipt['rates'] == rerun['rates']
    assert 0 < receipt['repeated_radius'] < .019
    readings = saved('brightness')
    for d in records.group(2):
        doc = receipt['histories'][d.key]
        info, tape, *_ = packet(d.key)
        visits, order, index, *_ = appointments(info)
        layers = sphere._layers(order, visits, False)
        sites, chord, min_chord = radius.guarantee(d)
        assert .155 < min_chord < .156
        assert doc['first_bound'] == pytest.approx(receipt['travel']/min_chord)
        used = {0}
        for item in doc['triples']:
            i, j, b = item['homes']
            assert used.isdisjoint({i,j,b}) and len({i,j,b}) == 3
            used.update([i,j,b])
            e, f = item['edge'], item['corner']
            assert d.mesh.pair[e].tolist() == [i,j]
            assert f in info['faces'][b] and sites[e,f] == b
            assert chord[e,f] > .25 and item['chord'] == pytest.approx(chord[e,f])
            assert item['last'][0]-item['first'][0] >= 13
            for t, n in (item['first'],item['last']):
                bits = d.offers[t-1].copy()
                bits[e] ^= True
                stock = d.stock[t-1].copy()
                code = sphere._pass(stock,layers,bits[index].astype(int))
                assert 0 in stock and 2 in stock
                v = code[d.mesh.pair[:,0],d.mesh.slot[:,0]].astype(int)
                delta = v//3%3-v//27-d.gains[t-1]
                assert abs(delta[e]) == 1 and n != 0
                assert delta @ d.C[:,f] == n
        for field in ('first','last'):
            raw = readings[field]['rows'][d.key]
            assert raw == power.observed(d,doc['triples'],field)
            for row in raw:
                a = tape['rate'][row['received']-1,row['corner']]
                np.testing.assert_array_equal(a,row['channel'])


def test_power_counts():
    # Noncentral tail by direct Poisson mixture at and below each threshold.
    receipt = saved('brightness')
    for tag in ('first','last'):
        table = receipt[tag]
        for key in [*table['groups'], 'pooled']:
            doc = table['pooled'] if key == 'pooled' else table['groups'][key]
            raw = table['rows']
            values = sum(raw.values(), []) if key == 'pooled' else raw[key]
            n = len(values)
            assert doc['unique'] == n
            norms = [np.dot(v['channel'],v['channel']) for v in values]
            factors = [min((2*sin(v['change']/k))**2 for k in [18,12]) for v in values]
            m = doc['lower_count']
            for k in {max(0,m-1),m}:
                centers = sorted(min(13.,.01/f) for f in factors)
                mean = (13*k+sum(centers[k:]))/6
                steps = np.arange(int(mean+20*np.sqrt(mean)+100))
                p = poisson.pmf(steps,mean) @ chi2.sf(sum(norms)/3,4*n+2*steps)
                assert (p < power.ALPHA) == (k < m)
                assert p == pytest.approx(doc['last_rejected' if k<m else 'first_kept'], abs=1.e-9)
    assert receipt['first']['pooled']['lower_count'] == 145
    assert receipt['last']['pooled']['lower_count'] == 67
