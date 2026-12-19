"""Audit terminal readings from local chains and independent, ordered port products."""
import numpy as np
import pytest
from scipy.sparse.csgraph import shortest_path

from ..chime import ports, sphere
from ..unison import versions
from ..unison_dwell.read import receive
from ..unison_weave import law as weave
from .law import HERE
from . import seal_rates as sc, seal_returns as sr, travel


@pytest.fixture(scope='module')
def books():
    return {k:sc.record(k) for k in sc.seal_clock.KEYS}


def test_local_checks_and_trigger_times(books):
    for key, rows in books.items():
        folder = HERE/'records'/key
        info, tape, _, receipts = receive(folder)
        with np.load(folder/'versions.npz', allow_pickle=False) as f:
            book = dict(f)
        versions.audit(info, tape, book)
        base = sc.seal_clock.read(key)
        for field in ('home', 'plus', 'offset', 'cross'):
            np.testing.assert_array_equal(rows[field], base[field])
        np.testing.assert_array_equal(rows['delivery'], base['delay'])
        np.testing.assert_array_equal(rows['tail'], base['age'])
        t = info['passes']
        # Reconstruct each arrival shell by graph distance, independently
        # of the inbox's flooding or the synchronous hash replay.
        links = np.asarray(info['neighbors'])
        n = len(links)
        adj = np.zeros((n, n))
        adj[np.arange(n)[:, None], links] = 1
        distance = shortest_path(adj, directed=False, unweighted=True).astype(int)
        np.testing.assert_array_equal(rows['delivery'], distance.max(axis=1)+1)
        for h, row in enumerate(rows):
            routes = sorted([(i, int(d), None) for i,d in enumerate(distance[h])],
                            key=lambda p:p[1])
            versions.check_seal(routes, t, h, book['active_root'][h],
                                receipts[0]['active_sha256'], 1 if row['plus'] else -1,
                                book['local_root'][h])
        with pytest.raises(ValueError, match='seal'):
            versions.check_seal(routes, t, h, book['active_root'][h],
                                receipts[0]['active_sha256'], -1 if row['plus'] else 1,
                                book['local_root'][h])


def test_silent_exposure_without_tail_reader(books):
    theta, beta = .47, .81
    for key, rows in books.items():
        info, tape, _, _ = receive(HERE/'records'/key)
        t, n = info['passes'], len(rows)
        codes = sphere._codes(info).reshape(n, t, 3)
        _, order, index, port = weave.setup(info)
        reset = weave.PLUS
        psi = np.tile(reset, (n,1))
        count = np.zeros(n, int)
        # Reapply turns by contact layers, advancing before the turns.
        # An exchange triggers a reset at both ends, so carried values
        # cannot contribute to the terminal reading in that write.
        layers = sphere._layers(order, info['partners'], True)
        for k in range(t):
            psi[:,3:] *= np.exp(-1j*theta)
            z = (tape['lo'][k]-tape['hi'][k])/(2*np.sqrt(3))
            c = np.expm1(1j*z)[:,None,None]
            U = np.eye(5)+c*ports.P[port]+c.conj()*ports.Q[port]
            for ids,i,j,_,_ in layers:
                gates = U[index[ids]]
                psi[i] = (gates @ psi[i,:,None])[...,0]
                psi[j] = (gates.conj().transpose(0,2,1) @ psi[j,:,None])[...,0]
            trigger = versions.changes(codes[:,k])
            psi[trigger] = reset
            count += 1
            count[trigger] = 0
        np.testing.assert_array_equal(count, rows['tail'])
        psi[:,3:] *= np.exp(-1j*beta*rows['delivery'][:,None])
        predicted = abs(np.sum(weave.TEST[np.arange(n)%2].conj()*psi, axis=1))**2
        p = sc.cf.plus(rows, theta*count+beta*rows['delivery'])
        np.testing.assert_allclose(p, predicted, rtol=0, atol=1.e-12)


def test_log_tangent_and_identification(books):
    for key, r in books.items():
        anchors = sc.witnesses(r[r['charge'] == 0])
        if key.startswith('L1'):
            assert anchors == [] and np.all(r['delivery'] == 12)
            continue
        assert [(a,d) for a,d,*_ in anchors] == [(anchors[0][0]+i, anchors[0][1]+j)
                                                for i,j in [(0,0),(1,0),(0,1)]]
        for a,d,i,j,det in anchors:
            c = r['cross'][[i,j]]
            assert det > .043
            assert np.linalg.det(np.column_stack([c.real,c.imag])) == pytest.approx(det)
            assert np.all(r['tail'][[i,j]] == a) and np.all(r['delivery'][[i,j]] == d)
        x = np.array([0., .52, .23, np.pi, 6.28])
        y = np.array([0., .53, .25, 2.4, np.pi])
        for h in (.1, .001, 1.e-6):
            high = sc.box_score(r, x, y, h, h)
            for dx in (-h, 0., h):
                for dy in (-h, 0., h):
                    actual = sc.logp(r, x[:,None]+dx, y[:,None]+dy).sum(axis=1)
                    assert np.all(actual < high)


def test_cover_and_charged_holdout(books):
    data = np.concatenate([r for k,r in books.items() if k.startswith('L2-')])
    full = sc.cover(data, travel.RATE)
    single = sc.cover(data[data['charge'] == 0], travel.RATE)
    assert len(full['delivery']) == 1 and len(single['delivery']) == 2
    assert .5181 < full['active'][0][0] < np.pi/6 < full['active'][0][1] < .5285
    assert .5181 < full['delivery'][0][0] < np.pi/6 < full['delivery'][0][1] < .5377
    assert .965 < full['ratio'][0] < 1 < full['ratio'][1] < 1.018
    assert .247 < single['delivery'][0][0] < .25 < single['delivery'][0][1] < .256
    result = sc.panel(data, travel.RATE)
    with pytest.raises(ValueError):
        sc.seal_test(data, travel.RATE, .05)
    with pytest.raises(ValueError):
        sc.seal_test(data[data['tail'] == 0], travel.RATE, 0)
    assert result['charged']['n'] == 21 and result['charged']['plus'] == 19
    assert result['both']['n'] == 66 and result['both']['plus'] == 61
    assert 7.02 < result['charged']['log_gain'] < 7.03
    rates = sc.charged_test(data[data['charge'] != 0], travel.RATE)
    assert .56 < rates['alias_gain'] < rates['alias_witness'] < .565 and rates['best_gain'] < .59
    assert len(rates['outer']) == 14


def test_exact_charge_control(books):
    from itertools import product

    result = sc.matched_shift({k:r for k,r in books.items() if k.startswith('L2-')})
    # Assign the one minus to every possible address in the five groups.
    groups = [(5,2,-1), (3,1,1), (7,2,1), (12,5,1), (10,2,-1)]
    values = [sum(w*(i<k) for i,(_,k,w) in zip(address, groups, strict=True))
              for address in product(*(range(n) for n,_,_ in groups))]
    assert len(result['informative']) == 5 and result['score'] == 2
    assert len(values) == result['allocations']
    assert sum(v >= 2 for v in values)/len(values) == result['upper']
    assert result['two_sided'] == pytest.approx(67/225)


def test_same_level(monkeypatch):
    # The L1 angle was only used as a numerical cross-check in travel.prep.
    monkeypatch.setattr(travel, 'RATE', np.pi/6)
    result = sr.same_level()
    assert result['terminal'] == 1259
    assert result['active'] == 4390
    assert len(result['delivery']) == 2
    assert result['delivery'][-1][-1] < .544
    assert result['bound']['0.55'] == 4.3
    assert 4.07 < result['bound']['0.63'] < 4.09
    assert result['moving']['0.55']['shorter'] > 4
    assert result['moving']['0.55']['endpoints'] < .2


def test_vacancy_returns_and_alias(books):
    result = sr.run()
    assert list(result['counts'].values()) == [9,15,14,16]
    assert list(result['survivors'].values()) == [0,0,0,2]
    first, second = result['returns']
    assert [first['homes'],second['homes']] == [[301,293,301],[82,83,82]]
    assert first['gap'] > .0033 and second['gap'] > .005
    key = 'L2-9093'
    rows = books[key]
    assert rows['tail'][[13,199,274,20]].tolist() == [0]*4
    reverse = [r for r in sr.trips(key, True) if r['seal'] is not None]
    for r, back in zip(result['returns'], reverse, strict=True):
        assert all(r[k] == v for k,v in back.items())
        assert rows['charge'][r['seal']] == -1
    # The 22-write pair fixes 22w modulo 2pi. Only one of its
    # alternatives matches the odd 23-write probability.
    grid = (np.pi/6 + 2*np.pi*np.arange(22)/22) % (2*np.pi)
    assert np.flatnonzero(abs(np.sin(23*grid)+.5)<1.e-10).tolist() == [0]
    w = np.pi/6+2*np.pi
    assert .845*np.sqrt(1-(1/13)**2) > .8
    phase = w*(rows['delivery']+rows['tail']/13)
    np.testing.assert_allclose(sc.cf.plus(rows, phase),
                               sc.cf.plus(rows, np.pi/6*(rows['delivery']+rows['tail'])),
                               atol=1.e-12, rtol=0)
