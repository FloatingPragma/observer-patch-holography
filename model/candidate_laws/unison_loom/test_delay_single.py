"""Check the individual order witnesses using no cross-settlement measurements."""
import json
from itertools import combinations

import numpy as np

from . import delay_order, delay_chart, delay_single


def test_single_settlement():
    root = delay_chart.HERE
    ledger = json.loads((root/'delay_readings.json').read_bytes())
    certificates = json.loads((root/'delay_single.json').read_bytes())
    assert list(certificates)==delay_chart.KEYS[4:]
    for key,entry in certificates.items():
        record = ledger[key]
        d = entry['certificate']
        y,counts = delay_single.local(record,'odds')
        assert counts==entry['odds'] and counts['miss']==0
        def edges(z):
            a = 144*z-12*z.sum(0)-12*z.sum(1)[:,None]+z.sum()
            return {(j,k) for j,k in combinations(range(12),2) if a[:,j]@a[:,k]>0}
        xy = delay_chart.geometry()
        target = {(j,k) for j,k in combinations(range(12),2) if xy[j]@xy[k]>0}
        assert set(map(tuple,d['edges']))==edges(y)==target
        obs,c = delay_single.local(record,'observed')
        assert c==entry['primary']
        assert sorted(edges(obs)^target)==list(map(tuple,entry['primary_differences']))
        gap = d['chart']['gap']
        split = d['lower']
        assert split['gap']>=gap
        forms = set()
        for i,k in split['pairs']:
            p = (y[i]-y[k])[split['detectors']]
            assert np.min(abs(p))>=split['gap']
            forms.update([tuple(p>0),tuple(p<0)])
        assert len(forms)==14 and all(0<sum(q)<4 for q in forms)
        a,b = np.array(d['units']),np.array(d['golden'])
        basis = a+(.5+.5*np.sqrt(5))*b
        np.testing.assert_allclose(basis@basis.T/(2.5+.5*np.sqrt(5)),xy@xy.T,atol=1.e-10)
        coord = d['chart']['points']
        assert delay_order.verify(y,a,b,coord,gap)==d['chart']['comparisons']
        # Explicitly realize each monotone calibration, including tied predictions.
        p = np.array(coord)
        raw = p[:,0,None]-p[:,1:]@basis.T
        tol = (gap-1)/2
        for j in range(12):
            for i,label in enumerate(raw[:,j]):
                value = max(y[raw[:,j]<=label+1.e-8,j])-tol
                assert abs(value-y[i,j])<=tol
