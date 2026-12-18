"""Check exact Wick normalization separately from the angular input spectrum."""
import json

import numpy as np
import pytest
from numpy.polynomial.hermite_e import hermegauss
from scipy.stats import f

from . import channels, surface
from .law import HERE


def test_two_wick_comparisons_do_not_select_the_kernel():
    points,weights = hermegauss(8)
    weights = np.outer(weights,weights)/(2*np.pi)
    x = points[:,None]
    A,B = channels.wick(x)
    for mu in [-1.,0.,(-3+np.sqrt(84))/15,.5,1.]:
        d = channels.analytic_dot(mu)
        y = d*x+np.sqrt(1-d*d)*points[None,:]
        C,D = channels.wick(y)
        assert np.sum(weights*A*C)==pytest.approx(4*d*d,abs=1e-12)
        assert np.sum(weights*A*D)==pytest.approx(0.,abs=1e-12)
        assert np.sum(weights*B*D)==pytest.approx(128*np.pi**2*d**4,abs=1e-10)
        a,b = surface.harmonics(np.array([[0,0,1],[np.sqrt(1-mu*mu),0,mu]]))
        assert a@b/8==pytest.approx(d,abs=1e-13)
    assert abs(channels.analytic_dot((-3+np.sqrt(84))/15))<1e-13


def test_opening_modes_and_scale_free_likelihood():
    x = channels.readings('L2-7093')
    np.testing.assert_allclose(x[0],surface.read('L2-7093')['x0'],atol=1e-13)
    a,b = channels.powers(x).T
    q = (b/5)/(a/3)
    expected = sum(f.logpdf(q,5,3)-f.logpdf(q,5,3,scale=.6))
    assert channels.analysis(x,False)['direction_nats_over_fresh_chord']==pytest.approx(expected)
    out = channels.run()
    book = json.loads((HERE/'channels.json').read_bytes())
    for k in ('opening','fresh'):
        assert out['all'][k]['ratio']==pytest.approx(book['all'][k]['ratio'])
    assert out['all']['opening']['central95_ratio'][0] < .6
    assert out['all']['fresh']['n']==420
