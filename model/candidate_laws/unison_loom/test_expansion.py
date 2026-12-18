"""Independent integration, likelihood support and force-error checks."""
import json

import numpy as np
import pytest
from scipy.integrate import quad

from . import expansion as ex, step


def test_history_durations():
    t = ex.WINDOW
    for g in (*ex.DOMAIN, -.0000005, .00002, 0., .5):
        a,b = ex.clock(g)
        for n in [1,8,t]:
            assert a[n] == pytest.approx(quad(lambda s:1/(1-g*s/t),0,n)[0], abs=1e-10)
            assert b[n] == pytest.approx(quad(lambda s:(s/t)/(1-g*s/t)**2,0,n)[0], abs=1e-9)
        assert np.all(np.diff(a) > 0)
    with pytest.raises(ValueError):
        ex.clock(1.)


def test_angle_boxes_cover_the_exact_sign_law():
    key = 'L1-8092'
    book = json.loads((ex.HERE/'manifest.json').read_bytes())
    d = ex.cf.observations(key,book)
    ceiling = ex.upper_bound(d)
    np.testing.assert_allclose(ex.phase(d,0.),d['age'])
    for u,v,y,z in [(0.,2*np.pi,*ex.DOMAIN),(.61,.615,-.91,-.9),
                    (.51,.52,-.00001,.00001), (1.,1.02,.72,.75)]:
        high = ceiling(u,v,y,z)
        for theta in np.linspace(u,v,5):
            for gamma in np.linspace(y,z,5):
                p = ex.cf.plus(d,theta*ex.phase(d,gamma))
                ll = np.log(np.where(d['plus'],p,1-p)).sum()
                assert ll <= high+1e-9


def test_error_matrices_and_null_step():
    key = 'L2-8093'
    book = json.loads((ex.HERE/'manifest.json').read_bytes())
    arrays = ex.trial(key,book)
    a,b,V,U = arrays
    const = step.trial(key,book)['forecast_raw']
    np.testing.assert_allclose([a.sum(),b.sum(),V.sum(),U.sum()],const,atol=1e-8)
    assert np.linalg.eigvalsh(V).min() > 0 and np.min(U)>0
    assert np.count_nonzero(np.triu(V,2)) == 0
    for g in ex.GROWTH:
        a,b,V,U = ex.stats(arrays,g)
        best = ex.field_test(arrays,g)
        for gain in np.r_[0.,np.logspace(-3,3,90)]:
            r = a-b*gain
            assert best['chi2'] <= r@np.linalg.solve(V+U*gain**2,r)+1e-7
        assert best['upper_p'] == pytest.approx(np.exp(-best['chi2']/2))


def test_all_records():
    result = ex.run()
    saved = json.loads((ex.HERE/'expansion.json').read_bytes())
    assert result['receipts'] == saved['receipts']
    for key in ('L2','shorter'):
        for group in ('replay','independent'):
            item = result[key][group]
            assert item['signs'] == saved[key][group]['signs']
            assert item['outer'] == pytest.approx(saved[key][group]['outer'])
            assert item['outer'][0] < 1 < item['outer'][1]
            for g, value in item['controls'].items():
                assert value == pytest.approx(saved[key][group]['controls'][g],abs=1e-6)
        for g,data in result[key]['field'].items():
            assert data == pytest.approx(saved[key]['field'][g],abs=1e-7)
