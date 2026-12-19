"""Check the joint mask, the independent meter probabilities and the clock aperture."""
from itertools import product

import numpy as np
import pytest

from ..chime import ports
from ..unison_loom import connection as cn
from . import local_triple as sky, two_centres as tc
from .test_thermal import MANIFEST, compare, saved
from .test_round_trip import terminal


def alternate(info, m, gains, z):
    """Use a different matrix exponential and loop traversal."""
    mesh = cn.Mesh(info)
    d, v = np.linalg.eigh(ports.H[m.port])
    links = (v*np.exp(1j*z[:, None]*d)[:, None, :])@cn.adj(v)
    field = np.zeros_like(links)
    rows = []
    for j in gains:
        rings, grad = mesh.evaluate(links)
        rows.append(cn.channels(rings))
        links, field = mesh.step(links, field, j, grad)
    return tc.local(np.array(rows), np.array(info['faces'])[tc.HOMES])


@pytest.mark.parametrize('key', [k for k in MANIFEST if k.startswith('L2')])
def test_word(key):
    receipt = MANIFEST[key]['receipts']
    tri, means, y, answer = sky.experiment(key, receipt)
    info, tape, _ = tc.round_trip.receive(key, receipt)
    expected = saved('local_triple')['histories'][key]
    assert tri == expected['sources'] == [12, 30, 41]
    assert answer == expected['recorded']
    m, J, z = tc.assignments(info, tape['lo']-tape['hi'])
    sign, mag = tc.encoded(z)
    design = tc.layout(info)
    _, sites = sky.select(design)
    base, b = sky.conceal(mag, sites)
    assert b == answer
    for i, setting in enumerate(sky.options(base, sites)):
        labels, a = sky.conceal(setting, sites)
        np.testing.assert_array_equal(labels, base)
        assert a == i
        choice = tc.opening(sign, setting)
        np.testing.assert_array_equal(np.sign(choice), sign)
        if i == b:
            np.testing.assert_array_equal(mag, setting)
            choice = z  # Check the unrounded recorded opening independently.
        np.testing.assert_allclose(alternate(info, m, J, choice), means[i], atol=2.e-5, rtol=0.)
    for end in (11, 22, 33, 44):
        data = sky.readout(means, y, end)
        ref = expected['windows'][str(end)]
        # At 11 the gain of the weaker site is below 3e-7. Directions
        # from the tiniest singular values are not portable.
        if end > 11:
            compare(data, ref)
        else:
            assert data['gain'] < 1.e-6 and ref['gain'] < 1.e-6
            for v, w in zip(data['stations'], ref['stations'], strict=True):
                compare(v['raw'], w['raw'])
    for h in range(2):
        panel = means[:, h].reshape(8, -1)
        P = sky.decoder(sky.modes(panel), data['gain'])
        assert np.max(abs(P@P.T-np.eye(3))) < 1.e-10
        calibrated = (panel-panel.mean(0))@P.T/np.sqrt(3.)
        np.testing.assert_allclose(calibrated, data['gain']*sky.SIGNS, atol=1.e-10)
        # Solve directly for the minimum-norm unbiased linear reader.
        trans = np.linalg.lstsq((panel-panel.mean(0))/np.sqrt(3.), sky.SIGNS, rcond=1.e-10)[0]
        assert 1/np.linalg.norm(trans, 2) == pytest.approx(data['stations'][h]['limit'])


def test_assignment_ranks():
    result = saved('local_triple')
    d = list(result['histories'].values())
    for field in ['raw', 'triple']:
        tables = [sky.ranks(v['windows']['44'], field) for v in d]
        observed = sum(t[:, v['recorded']] for t, v in zip(tables, d, strict=True))
        total = np.zeros(3)
        for ix in product(range(8), repeat=4):
            val = sum(t[:, i] for t, i in zip(tables, ix, strict=True))
            total += val >= observed-1.e-8
        np.testing.assert_array_equal(total, result['ranks'][field])
    assert result['ranks']['raw'] == [1, 1, 1]


def test_hand_records():
    output = tc.clocks()
    compare(output, saved('centre_hands'))
    for k, values in output.items():
        info, tape, signs = tc.round_trip.receive(k, MANIFEST[k]['receipts'])
        for row in values:
            for t, h, bit in zip(row['writes'], row['receivers'], row['signs'], strict=True):
                assert signs[t-1, h] == 2*bit-1
                assert t < tc.T
            last = row['last']
            assert last['last']+last['covered'] == tc.T <= last['end']
            tol = .001 if last['end'] > tc.clock.STOP and not last['private'] else 1.e-6
            terminal(info, tape, signs, last, atol=tol)
