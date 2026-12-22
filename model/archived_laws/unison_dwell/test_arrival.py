import json
from pathlib import Path

import numpy as np

from ..unison.round_screen import geometry, receive, law
from . import arrival, boundary, check_arrival, counter, read

HERE = Path(arrival.__file__).parent


def test_impulse_removed_at_listeners_and_no_future_choice():
    log,tape,_,_ = read.receive(HERE/'repeat'/'L1-3402')
    flow = receive.loads(log,{k:v for k,v in tape.items() if k!='lab'})
    c = geometry.chart(log['faces'])
    G,m2 = read.matrices(c)
    r = tape['rate'][:,:,1]
    d = counter.replay(c,r)
    force,wave,mask = arrival.arrival(c,G,m2,flow,d)
    assert not mask[0].any() and np.any(wave[1]!=0)
    for t in range(len(flow)-1):
        assert not mask[t+1,c.edges[flow[t]!=0]].any()
        old = boundary.directions(c,G,m2,d[t])[1]
        new = boundary.directions(c,G,m2,d[t+1])[1]
        propagated = force[t]-law.H**2/2*(old+new)@(d[t]*force[t])
        np.testing.assert_allclose(propagated[mask[t+1]],wave[t+1,mask[t+1]],atol=1.e-13)
    r[1:] = 999.
    _,again,mask2 = arrival.arrival(c,G,m2,flow,counter.replay(c,r))
    np.testing.assert_array_equal(wave[1],again[1])
    np.testing.assert_array_equal(mask,mask2)


def test_independent_conditional_forecast_on_real_receipts():
    saved = json.loads((HERE/'arrival.json').read_text())['new']
    first = saved['rows'][0]
    folder = HERE/'repeat'/first['key']
    live = arrival.trial(folder)
    receipts,check = check_arrival.work(folder)
    assert receipts==live['receipts']==first['receipts']
    for j,name in enumerate(('remote','full')):
        for k,test in enumerate(('vs_stop','vs_reverse')):
            for v in [live,first]:
                np.testing.assert_allclose(v[name][test],check[:,2*j+k],atol=1.e-10)
    assert saved['remote']['unit_minus_cancel']>np.log(40)
    assert saved['remote']['unit_minus_reverse']>np.log(40)
    assert saved['remote_readings']==34070
    assert saved['exposed']==16354


def test_two_controls_identify_quadratic_profile():
    info = 18.
    best = .72
    def ll(a):
        return -.5*info*(a-best)**2
    p = arrival.profile([dict(vs_stop=[ll(1)-ll(0)],vs_reverse=[ll(1)-ll(-1)])])
    np.testing.assert_allclose([p['gain'],p['information']],[best,info])
    np.testing.assert_allclose([ll(1)-ll(u) for u in p['retained']],np.log(20))
