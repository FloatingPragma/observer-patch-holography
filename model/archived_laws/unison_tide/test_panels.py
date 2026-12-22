"""Finite source identity, independent comparison of drifts, and panel accounting."""
import json
from hashlib import sha256

import numpy as np

from . import law, metric, repeat


def data(filename):
    return json.loads((law.HERE/filename).read_bytes())


def test_settled_panels():
    prior = set()
    for root,manifest,scores,keys in [
        ('records','manifest.json','scores.json',law.BOOKINGS),
        ('repeat','repeat_manifest.json','repeat.json',repeat.NEW)
    ]:
        book = data(manifest)
        rows = data(scores)['trials']
        assert [r['key'] for r in rows]==[f'L{l}-{s}' for l,s in keys]
        assert set(book)=={r['key'] for r in rows}
        for r in rows:
            item = book[r['key']]
            assert r['key'] not in prior
            prior.add(r['key'])
            folder = law.HERE/root/r['key']
            for file,digest in item['files'].items():
                assert sha256((folder/file).read_bytes()).hexdigest()==digest
            log = json.loads((folder/'home.json').read_bytes())
            x = np.array(log['initial_loads'])-1
            y = np.array(log['final_loads'])-1
            assert x.sum()==y.sum() and y@y==abs(x.sum())
            assert x@x==r['opening_nonsingles']==2*r['strict']+abs(x.sum())
            assert len(x)==20*4**log['level']
            assert r['writes']==log['passes']<=256
            assert r['receipts']==item['receipts']
            a,b = item['receipts']
            assert (a['receiver'],b['receiver'])==(0,len(x)-1)
            assert a['active_sha256']==b['active_sha256']
    assert len(prior)==16


def test_repeat_summary_and_metric_digests():
    result = data('repeat.json')
    trials = result['trials']
    summary = result['summary']
    assert result['hand_calibration']==data('scores.json')['hand_calibration']
    for k in ('writes','signs','strict'):
        assert summary[k]==sum(t[k] for t in trials)
    longest = max(trials,key=lambda r:r['writes'])
    assert summary['longest']==longest['key']
    for m in ('position','hand','joint'):
        for name,entry in summary[m].items():
            values = [t['gains'][m][name] for t in trials]
            assert entry['wins']==sum(v>0 for v in values)
            np.testing.assert_allclose(entry['total'],sum(values))
            np.testing.assert_allclose(entry['shorter'],sum(values)-longest['gains'][m][name])
    for k,panel in data('metric.json').items():
        meta = data('repeat_manifest.json' if k=='repeat' else 'manifest.json')
        for t in panel['trials']:
            assert meta[t['key']]['receipts'][0]['active_sha256']==t['sha256']
        assert metric.score(panel['trials'])==panel['summary']


def test_single_increment_distribution():
    """Independent basis columns for both position errors, drift and rate noise."""
    q = 3
    h = s = 1/3
    L = np.array([[.4,0.,0.],[.18,.5,0.],[-.15,.3,.25]])
    C = L@L.T
    d = np.array([[.5,.5,.5],[.25,.4,.65]])
    mean = d.mean(axis=1)
    p = np.array([2.,-7.,5.])
    y0 = np.array([1.5,-.7,.9])
    for key,b in metric.POWERS.items():
        A = d[1]*(d[1]/mean[1])**b
        def scalar(x):
            eo,ec,dr,rate = x.reshape(4,q)
            delta = h*A*p+L@(ec-eo)+np.sqrt(s/2)*dr
            z = metric.forecast(np.array([y0,p+rate/np.sqrt(2*s)]),
                                np.array([p,delta]),C,d,mean)[key]
            return z['numerator']/np.sqrt(z['variance'])
        assert abs(scalar(np.zeros(4*q)))<1.e-14
        np.testing.assert_allclose(sum(scalar(x)**2 for x in np.eye(4*q)),1.,atol=1.e-14)


def test_capped_memory_constants():
    assert (150*42**255).bit_length()+1==1384
    assert 365*4**256<2**521
    assert 3*493056*2**-66<2**-41
    assert 4*130+2*21+19==581
    assert 2**.5+25.55/12<4
