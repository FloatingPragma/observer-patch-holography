"""Verify simultaneous quiet-current controls on the delivered coefficients."""
import json
from fractions import Fraction
from math import prod, sqrt
import numpy as np
import pytest
from scipy.stats import binom, ncx2

from . import windows as w, residual
from .law import HERE
from .surface_forecast import drive, oscillator
from .surface import read


def test_bound_and_counts():
    # Under independent signs the exact binomial tail is bounded at all cutoffs.
    for n in [1,16,192,704]:
        for k in range(n+1):
            assert binom.sf(k-1,n,.125)<=w.upper(n,k)*(1+1.e-10)
    with pytest.raises(ValueError):
        w.report(np.zeros((4,4)))
    with pytest.raises(ValueError):
        w.groups('L2-7093',88)
    r = w.run()
    archived = json.loads((HERE/'windows.json').read_bytes())
    for name,row in r.items():
        for k,x in row.items():
            saved = archived[name][k]
            assert x.keys() == saved.keys()
            assert all(x[field] == saved[field] for field in x if field != 'upper')
            # Squaring exp(-n D(agree/(2n) || 1/16)) gives a rational.
            # Check both floating evaluations against it, including tiny tails.
            n, a = x['n'], x['agree']
            b = 2*n-a
            exact = 1 if 8*a <= n else Fraction(n,8*a)**a * Fraction(15*n,8*b)**b
            for record in (x, saved):
                assert record['upper'] == pytest.approx(sqrt(exact), rel=1e-13, abs=0)
    assert [r['24_all'][k]['agree'] for k in ['closing','paired','difference']]==[50,67,26]
    counts = [r['full_L2-'+str(s)]['paired']['n']//8 for s in (6093,7093,8093,9093)]
    assert counts==[41,21,16,10]
    assert prod(i*(i+1) for i in counts)*r['full_all']['paired']['upper'] < 6.34e-10


def test_residual_through_loop_forecast():
    # Independent calculation using the predicted magnetic traces and projected current.
    key = 'L2-7093'
    info,tape,_,_ = w.receive(HERE/'records'/key)
    d = read(key)
    mean = oscillator(d,drive(info,tape['lo']-tape['hi'],d))[2::3]
    paired = (d['y'][:24]+d['o'][1:25])/2
    x = residual.residuals(key)['active']
    np.testing.assert_allclose(x.reshape(8,24).T,(paired-mean)*np.sqrt(2/3),atol=2e-10)


def test_detector_bound():
    assert residual.rms_bound(1,768)==0.
    data = residual.run()
    archived = json.loads((HERE/'residual.json').read_bytes())
    for key,x in data['records'].items():
        np.testing.assert_allclose(x,archived['records'][key],atol=2e-9)
    for k,row in data['scores'].items():
        assert ncx2.cdf(row['chi2'],row['n'],row['n']*row['upper_rms']**2)==pytest.approx(.05)
        assert row['signs']==pytest.approx(archived['scores'][k]['signs'])
    assert .4165<data['scores']['active']['upper_rms']<.4166
    assert data['scores']['no_loop']['tail']<1.e-56
    assert min(x['upper'] for x in data['scores']['active']['moments'].values())>.07
