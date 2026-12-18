"""Check the two-echo threshold, alternative delays and static clock limit."""
import json
from math import cosh, exp, log
import pytest

from .echo_budget import HERE, limits, run


def test_threshold():
    with pytest.raises(ValueError):
        limits(0.)
    for g in [1.e-5,.12,log(2),2.59,3.005]:
        x = limits(g)
        t = x['first_flight_limit']
        assert exp(-g*t)+exp(-g)==pytest.approx(1.)
        assert (1-exp(-g*t))/2==pytest.approx(x['first_range_limit'])
    assert limits(log(2))['first_flight_limit']==pytest.approx(1.)


def test_two_replies():
    y = run()
    saved = json.loads((HERE/'echo_budget.json').read_bytes())
    assert y['matched']==pytest.approx(saved['matched'],abs=1.e-20)
    assert y['example']==dict(origin=119,sign=1,matches=[[2,11,20],[3,12,21]])
    assert y['noncentral_traces']==1051
    assert 0<y['matched']['first_flight_limit']<.017
    assert y['l1_low']['first_flight_limit']<.03
    z = y['waiting_control']
    assert min(z.values())>0
    # Reconstruct both delays in conformal units without the algebraic shortcut.
    g = y['matched']['gamma']
    for (s,_,end),k in zip(y['example']['matches'],['first_spare','second_spare']):
        window = exp(-g*(s-2))-exp(-g*(end-2))
        assert window==pytest.approx(2*z['range_at_first_send']+z[k])
    assert 1/cosh(13*y['static_gamma_ceiling'])>.5768
    assert y['fraction']<.03
