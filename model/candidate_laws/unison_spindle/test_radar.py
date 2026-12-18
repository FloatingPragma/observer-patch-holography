from collections import Counter
from decimal import Decimal as D, localcontext
import json

import numpy as np

from . import radar
from .clock import HERE


def test_paths_angles_and_lengths():
    got = radar.report()
    saved = json.loads((HERE/'radar.json').read_bytes())
    for key, result in got.items():
        witness = result['nearest']
        info, _, _, _ = radar.receive(HERE/'records'/key)
        path = witness['path']
        assert path[0] == 0 and path[-1] == witness['home']
        assert all(i in info['neighbors'][j] for i, j in zip(path, path[1:]))
        assert info['passes']-witness['send'] == 2*(len(path)-1)
        assert witness['broad_hops'] >= 3
        assert sum(v[0] for v in result['links'].values()) == 4640
        assert result['links'] == saved[key]['links']
        assert result['alpha_floor'] > 2.34
        assert result['furthest']['direct_max_writes'] < .003
        with localcontext() as ctx:
            ctx.prec = 240
            for choice in ('nearest', 'furthest'):
                w = result[choice]
                a = D(str(result['alpha_floor']))
                k, end = w['send'], w['end']
                ratio = sum((-a*i).exp() for i in range(k-2, end-2))
                assert ratio < 1
                expected = -(D(1)-ratio*(1-(-a).exp())).ln()/a
                assert abs(float(expected)/saved[key][choice]['direct_max_writes']-1) < 1.e-10
                cutoff = w['if_missed_max_HP']
                for x, greater in [(cutoff-1.e-8, True), (cutoff+1.e-8, False)]:
                    assert (sum((-D(str(x))*i).exp() for i in range(k-2, end-2)) > 1) == greater
        # Direct parity check on this inbox, without trusting the search basis.
        cert = radar.cutoff_dimension.proof(radar.seal_clock.distances(info['neighbors']))
        opp = cert['opposite']
        assert all(i != j and i == opp[j] for i, j in enumerate(opp))
        p = cert['path']
        count = Counter()
        for c in cert['cycles']+[p+[opp[i] for i in p[1:-1]]]:
            for a, b in zip(c, c[1:]+c[:1]):
                assert b in info['neighbors'][a]
                count[tuple(sorted((a, b)))] += 1
        assert all(x % 2 == 0 for x in count.values())
        assert max(map(len, cert['cycles'])) <= 6
