"""Check the two causal bounds without the optical chart or a shared zero."""
from math import acosh, asinh, atan2, cosh, exp, hypot, log10, sinh

import numpy as np
import pytest
from scipy.integrate import quad

from . import inboxes, spacing
from .test_thermal import MANIFEST, saved, compare


def expansion(h, start, end):
    return quad(lambda t: exp(-h*t), start, end, epsabs=1.e-12)[0]


def separation(info, start, target):
    known = {start}
    for n in range(len(info['faces'])):
        if target in known:
            return n
        known.update({b for a in known for b in info['neighbors'][a]})
    raise ValueError('unreachable packet')


@pytest.mark.parametrize('key', MANIFEST)
def test_delivery(key):
    row = saved('inboxes')[key]
    info, tape, signs, pair = spacing.receive(inboxes.HERE/'records'/key)
    assert row['active_sha256'] == pair[0]['active_sha256'] == pair[1]['active_sha256']
    f = np.asarray(info['faces'])
    points = spacing.geometry.chart(f).xyz
    t, d = info['passes'], row['gap']
    for record, receipt in zip(row['records'], pair, strict=True):
        i, j = record['receiver'], record['origin']
        assert record['seal'] == receipt['local_sha256']
        assert record['hand'] == signs[t-1, j]
        assert record['closing'] == tape['close'][t-1, record['edge']]
        assert record['through'] in info['neighbors'][i]
        assert separation(info, j, record['through']) == d-1
        assert separation(info, i, j) == record['arrived']-record['sent'] == d
        assert record['arrived'] <= receipt['last_receipt']
    a = row['radius']
    x, y = points[row['vertices']]
    length = row['lengths']['vertices']
    assert length == pytest.approx(a*np.linalg.norm(x-y))
    assert row['lengths']['lower'] <= length <= row['lengths']['centres']
    assert length < row['slow_capacity']
    assert row['early_limit'] < .046
    for name, h in row['max_HP'].items():
        length = row['lengths'][name]
        if h is None:
            assert name == 'centres' and key.startswith('L1') and d < length
            continue
        assert expansion(h, t, t+d) == pytest.approx(length, abs=1.e-11)
        assert expansion(h*1.001, t, t+d) < length
        for delta in [-.6*d, -.05, .05, .7*d]:
            # B's clock starts delta periods after A's, on the assumed slicing.
            forward = expansion(h,t,t+d+delta)
            backward = expansion(h,t+delta,t+d)
            assert min(forward, backward) < length < max(forward, backward)
    ordinary = row['clocks']['ordinary']
    k = ordinary['HP_if_geodesic']
    assert ordinary['log10_reach'] == pytest.approx(log10(expansion(k,t,t+d)), abs=1.e-5)
    # Use the hyperboloid embedding and the local radial and transverse axes.
    centres = points[f].mean(axis=1)
    centres /= np.linalg.norm(centres, axis=1)[:, None]
    for model in row['clocks'].values():
        k = model['HP_if_geodesic']
        chi = asinh(k*a)
        for frame in model['stationary']:
            i, j = frame['observer'], frame['other']
            cosine = centres[i]@centres[j]
            dt = acosh(1+sinh(chi)**2*(1-cosine))
            assert frame['echo'] == pytest.approx(2*dt/k, rel=1.e-12, abs=1.e-24)
            radial = sinh(chi)*cosh(chi)*(1-cosine)
            transverse = sinh(chi)*np.linalg.norm(np.cross(centres[i], centres[j]))
            assert hypot(radial, transverse) == pytest.approx(sinh(dt))
            assert frame['bearing'] == pytest.approx(atan2(transverse, radial), rel=1.e-12, abs=1.e-26)
            assert frame['maximum_angle'] < .6
            assert frame['maximum_range'] < d


def test_all():
    data = inboxes.report()
    compare(data, saved('inboxes'))
    assert data['L2-6093']['max_HP']['lower'] < .001
    assert data['L2-6093']['max_HP']['centres'] < .000116
