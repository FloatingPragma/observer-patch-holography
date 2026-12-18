"""Independent masking, gate counting and assignment enumeration for carried signs."""
from itertools import product
import json

import numpy as np
from scipy.special import erf, erfinv

from ..chime import sphere
from . import flight_hand as fh, flight, reader


def test_information_available_to_the_receiver():
    saved = json.loads((fh.HERE/'flight_hand.json').read_bytes())
    for level,seed in fh.BOOKINGS:
        key = f'L{level}-{seed}'
        info,tape,signs,*_,B = flight.packet(key)
        mesh = reader.layout(info)
        z = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
        paths = flight.tracks(key)
        for mode in ['local','distributed']:
            row = saved[mode]['records'][key]
            edges = fh.seams(info,B,mode=='distributed')
            assert row['targets']==edges
            q = erf(abs(z[edges])/np.sqrt(2))
            bits = (q>=.5).astype(int)
            truth = int(''.join(str(i) for i in bits[:3]),2)
            panel,answer = fh.word(z,edges)
            assert answer==truth==row['truth']
            if mode=='local':
                direct,_ = fh.field_tag.mask(z,edges)
                np.testing.assert_allclose(panel,direct,atol=1.e-10)
            w = q-np.floor(2*q)/2
            for i,candidate in enumerate(panel):
                # Independent XOR of the three flips and their four parities.
                a,b,c = [int(k) for k in f'{i^truth:03b}']
                flips = ([a,b,c,b^c,a^c,a^b,a^b^c]*3)[:len(edges)]
                expected = np.sign(z[edges])*np.sqrt(2)*erfinv(w+.5*(bits^flips))
                np.testing.assert_allclose(candidate[edges],expected,atol=1.e-6)
                assert np.all(np.sign(candidate)==np.sign(z))
            assert row['midpoint']<1.e-4
            take = fh.select(info,B,paths,edges)
            # Track every hand through the actual permutations.
            code = sphere._codes(info).astype(int).reshape(mesh.n,-1,3)
            marked = set(mesh.pair[edges].ravel())
            for t in range(len(take)):
                origin = np.arange(mesh.n)
                moved = np.zeros(mesh.n,int)
                for group in mesh.visits:
                    for e in group:
                        a,b = mesh.pair[e]
                        word = code[a,t,mesh.slot[e,0]]
                        if (word//27+word//9%3)%2 and word//27!=word//3%3:
                            origin[a],origin[b] = origin[b],origin[a]
                            moved[origin[[a,b]]] += 1
                for h,kind in zip(*np.where(take[t]>0)):
                    j = origin[h]
                    assert j not in marked and moved[j]==1 and signs[t,h]!=0
                    if not kind:
                        assert code[j,t,0]//27==code[h,t,-1]//3%3!=1
                    if take[t,h,kind]>=2:
                        around = set(info['faces'][h])&set(info['faces'][j])
                        for e in edges:
                            u,v = mesh.pair[e]
                            assert not (around&set(info['faces'][u])&set(info['faces'][v]))
            for d in (1,2,3):
                assert np.sum(take>=d)==row['groups'][f'both{d}']['n']


def test_scores_and_rank_against_all_openings():
    data = json.loads((fh.HERE/'flight_hand.json').read_bytes())
    for mode,doc in data.items():
        rows = list(doc['records'].values())[4:]
        for group in doc['L2']:
            truth = tuple(x['truth'] for x in rows)
            def score(choices):
                return sum(x['groups'][group]['log_weights'][c] for x,c in zip(rows,choices))
            observed = score(truth)
            n = sum(score(t)>=observed for t in product(range(8),repeat=4))
            assert n==doc['L2'][group]['tail_count']
        key = 'L2-7093'
        observed = fh.trial(key,mode=='distributed')
        for group,r in observed['groups'].items():
            np.testing.assert_allclose(r['log_weights'],doc['records'][key]['groups'][group]['log_weights'],
                                       atol=1.e-5,rtol=1.e-6)


def test_clock_from_separate_amplitudes():
    from . import flight_clock as fc
    doc = json.loads((fh.HERE/'flight_clock.json').read_bytes())
    hand = json.loads((fh.HERE/'flight_hand.json').read_bytes())['distributed']
    actual = []
    for key,entry in doc['counts'].items():
        candidates,answer,d = fc.panel(key)
        actual.append(d)
        # Same settings and signs, two computations of the calibrated outcome law.
        native = [fc.cf.score(x,np.pi/6) for x in candidates]
        np.testing.assert_allclose(native-np.logaddexp.reduce(native),
            hand['records'][key]['groups']['forward2']['log_weights'],atol=1.e-6)
        score = [fc.cf.score(x,doc['rate']) for x in candidates]
        np.testing.assert_allclose(score-np.logaddexp.reduce(score),entry['log_weights'],atol=1.e-6)
        assert answer==entry['truth']
    truth = np.concatenate(actual)
    assert len(truth)==714 and sum(truth['plus'])==221 and sum(truth['age']==1)==609
    # Dense scan independently checks exclusion of the trigger-only fit
    # with the exact disclosed settings. The bound itself covers between samples.
    def ll(phase):
        p = truth['offset']+np.cos(phase)*truth['cross'].real+np.sin(phase)*truth['cross'].imag
        return np.log(np.where(truth['plus'],p,1-p)).sum()
    fresh = ll(doc['rate']*truth['age'])
    trial = max(ll(a) for a in np.linspace(0,2*np.pi,5001))
    assert 3.40<doc['gains']['disclosed_one_phase']<=fresh-trial<3.50
    assert doc['word']['tail_count']==5
