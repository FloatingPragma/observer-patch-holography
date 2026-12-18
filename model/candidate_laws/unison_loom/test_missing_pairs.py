"""Check directed-pair costs and relaxed likelihood bounds against exact allocation."""
import json
from math import log,pi

import numpy as np
import pytest

from . import missing_pairs as missing, moving_hand as mh, clock_fit as cf
from .remote_trips import HERE, KEYS
from .latency import packet
from .remote_trips import Visits
from .test_moving_hand import propagated


def test_extra_pairs_and_scores():
    doc = json.loads((HERE/'missing_pairs.json').read_bytes())
    theta = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    panels = []
    for key in KEYS:
        info,*_ = packet(key)
        book = Visits(key)
        dist = propagated(info,book,True)
        d,n,f = missing.readings(key,theta)
        panels.append((d,n,f))
        used = set()
        for row,inside,whole in zip(d,n,f,strict=True):
            b,j = row['origin'],row['write']
            i = j-row['age']
            for slack,num in [(2,inside),(0,whole)]:
                count = 0
                for k in range(1,book.T+1):
                    if k-i+slack>=dist[b,0] or j-k+slack>=dist[0,b]:
                        continue
                    count += 1
                    if slack==0:
                        for pair in [(b,i,0,k),(0,k,b,j)]:
                            assert pair not in used
                            used.add(pair)
                assert count==num
        assert len(used)==2*sum(f)

    for tag,mirror in [('positive',False),('either',True)]:
        result = missing.evaluate(panels,theta,mirror)
        saved = doc[tag]['pooled']
        assert result['score']==pytest.approx(saved['score'],abs=1.e-4)
        for q in ['spans','origins','interior','whole']:
            assert result[q]['eight_tests']==saved[q]['eight_tests']
            assert result[q]['minimum']==saved[q]['minimum']
            assert result[q]['log_bound_previous']>log(20)

        # Integer dynamic program. At a budget just below the reported limit
        # even the best subset of signs cannot cross the threshold.
        x = np.concatenate([p[0] for p in panels])
        best = np.log(mh.optimum(x,mh.TIGHT,mirror))
        gains = np.log(mh.optimum(x,2*pi))-best
        score = cf.score(x,theta)-best.sum()
        for mode,index in [('interior',1),('whole',2)]:
            dp = np.zeros(saved[mode]['minimum'])
            for cost,gain in zip(np.concatenate([p[index] for p in panels]),gains,strict=True):
                dp[cost:] = np.maximum(dp[cost:],dp[:-cost]+gain)
            assert score-dp[-1]>log(20)
            assert score-dp[saved[mode]['eight_tests']-1]>log(160)
    assert doc['positive']['pooled']['whole']['eight_tests']==249
    assert doc['either']['pooled']['whole']['eight_tests']==163
