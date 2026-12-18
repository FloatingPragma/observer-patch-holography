from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.special import betaln

from ..chime import sphere
from . import motion


def test_gate_products_and_expectations():
    # Path A-B-C. Enumerate all openings and both signs on each contact.
    layers = [np.array([[0,0,1,0,0]]).T, np.array([[1,1,2,1,0]]).T]
    for start in product(range(3), repeat=3):
        runs = []
        for signs in product(range(2), repeat=2):
            x = np.array(start, dtype=np.uint8)
            sphere._pass(x,layers,np.array(signs))
            runs.append(x.astype(int)-1)
        v = np.asarray(start)-1
        mean,loss = motion.predict(v,layers)
        assert np.array_equal(mean,np.mean(runs,axis=0))
        assert loss == v@v - mean@mean
        assert (loss == 0) == (min(start)==max(start))


def test_interval_and_boundary():
    for k in [0,3,10]:
        lo,hi = motion.evidence(k,10)['interval95']
        assert lo <= k/10 <= hi
        for p in [lo,hi]:
            if 0<p<1:
                lr = betaln(k+1,11-k) - k*np.log(p) - (10-k)*np.log1p(-p)
                assert abs(lr-np.log(20))<1e-7


def test_receipts_and_accounting():
    folder = Path(motion.__file__).parent
    observed = json.loads((folder/'motion.json').read_text())
    manifest = json.loads((folder/'manifest.json').read_text())
    assert len(observed['trials']) == 8
    for trial in observed['trials']:
        m = manifest[trial['key']]
        assert m['variant']=='Counter'
        assert m['active_sha256']==trial['receipts'][0]['active_sha256']
        assert m['strict']==sum(r['opposite'] for r in trial['rows'])
    assert motion.trial(folder/'records'/observed['trials'][0]['key'])==observed['trials'][0]
    t = observed['totals']
    assert t['slow']==2708 and t['unequal']==5385
    assert t['contacts']==117240 and t['moved']==5900
    assert t['average_sse'] < t['frozen_sse']
