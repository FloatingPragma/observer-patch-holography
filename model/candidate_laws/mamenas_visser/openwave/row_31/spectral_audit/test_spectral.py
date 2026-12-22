import numpy as np
from .source_check import chart_rotations,exchange
from .instrument import spectral_lines


def test_observed_exchange_with_tracked_frame():
    chart_rotations()
    exchange()


def test_nonuniform_cycle_keeps_three_distinct_roots():
    n=5
    phases=np.array([.02,-.07,.03,-.08,.01])
    shift=np.array([1,2,3,4,0])
    data,control=spectral_lines(phases,np.zeros(n),shift,
                     [[(0,1),(2,3)],[(1,2),(3,4)]],np.random.default_rng(3101),False)
    for k,a in data.items():
        assert np.isclose(a['predicted_source_omega'],phases.mean()+2*np.pi*int(k)/n)
    assert control['below_reference']==1
