"""Independent clock ages and cone checks down to arbitrarily small placements."""
import json

import numpy as np

from . import compress, radar
from .clock import HERE


def test_closures():
    saved = json.loads((HERE/'compress.json').read_bytes())
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    charts = json.loads((radar.cutoff_events.HERE/'cutoff_events.json').read_bytes())
    for key, entry in saved.items():
        assert entry == compress.result(key, manifest[key])
        with np.load(HERE/'records'/key/'versions.npz') as book:
            t = entry['active_writes']
            assert max(book['seal']) == entry['last_seal']
            # Count gaps separately at each origin through its last active write.
            gaps = np.concatenate([np.diff([0, *(np.flatnonzero(a)+1), t])
                                   for a in book['hand'][:t].T])
            assert (gaps @ gaps) == entry['squared_ages']
            assert entry['coefficient'] <= 2859
            assert 49*(gaps @ gaps) <= 25*entry['coefficient']**2
        chart = charts[key]
        sites = np.array(chart['sites'])
        assert np.all(sites[320:, 3] > 0)
        # At scale 1 the alternative line uses consecutive multiples of
        # 1/10 in the integer coordinate units. At scale zero all internal
        # sites move to close and no causal slack becomes negative.
        assert (len(sites)-1)**2 < 100*min(x[1]**2 for x in
            json.loads((HERE/'radar.json').read_bytes())[key]['links'].values())
        assert min(sites[320:, 3])*10 > len(sites)-1
        for q, start in ((.999, 1.), (1., 1.), (1.001, .84)):
            b = start*q**np.arange(entry['last_seal'])
            assert b[:t].min() >= .84 and b[:t].max() <= 1.
            assert min(b) > .8
            h = -np.log(q)
            for s in (1., .01, 1.e-6):
                rem = np.log1p((1/q-1)*s)/h if h else s
                assert rem <= 1.002*s
