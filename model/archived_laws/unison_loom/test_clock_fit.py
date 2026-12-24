"""Checks of the origin convention, the continuous bound and real deliveries."""
import json

import numpy as np
import pytest
from scipy.linalg import expm

from ..chime import ports, sphere
from ..unison_weave import law as weave
from . import clock_fit as cf
from . import reader


def test_time_dependent_phases_against_ordered_contacts():
    key = 'L1-7092'
    info, tape, signs, _ = cf.receive(cf.HERE/'records'/key)
    diff = tape['lo']-tape['hi']
    links = reader.replay(info, tape, signs != 0, report=True)['U']
    d = cf.design(info, diff)
    visits, pairs, indices, port = weave.setup(info)
    w = sphere._codes(info).reshape(len(visits), -1, 3).astype(int)
    psi = np.tile(weave.PLUS, (len(visits), 1))
    increments = np.sin(np.arange(signs.size).reshape(signs.shape)*1.37)
    predicted = []
    for t, U in enumerate(links):
        psi[:, 3:] *= np.exp(-1j*increments[t, :, None])
        for (a, b), e in zip(pairs, indices, strict=True):
            turn = expm(1j*ports.H[port[e]]*diff[t, e]/np.sqrt(12))
            word = w[a, t, visits[a].index(b)]
            swap = abs(word//27-word//9 % 3) == 1 and word//27 != word//3 % 3
            x, y = turn @ psi[a], turn.conj().T @ psi[b]
            if swap:
                x, y = U[e].conj().T @ y, U[e] @ x
            psi[a], psi[b] = x, y
        for i in np.flatnonzero(signs[t]):
            predicted.append(abs(np.vdot(weave.TEST[i % 2], psi[i]))**2)
            psi[i] = weave.PLUS
    phases = np.array([increments[r['write']-r['age']:r['write'], r['origin']].sum()
                       for r in d])
    np.testing.assert_allclose(cf.plus(d, phases), predicted, rtol=0, atol=2e-13)
    np.testing.assert_allclose(cf.plus(d, phases+2*np.pi*d['age']), predicted,
                               rtol=0, atol=2e-13)
    assert np.any((d['age'] > 1) & (d['end'] != d['origin']))


def test_curve_cells_and_reference():
    manifest = json.loads((cf.HERE/'manifest.json').read_bytes())
    d = cf.observations('L1-8092', manifest)
    ll, upper = cf.curve(d, 53)
    for k, center in enumerate(2*np.pi*np.arange(53)/53):
        assert ll[k] == pytest.approx(cf.score(d, center), abs=1e-8)
        for dx in np.linspace(-1, 1, 11):
            assert cf.score(d, center+np.pi*dx/53) <= upper[k] + 1e-9
    # One age-one row and two age-two rows along the quadrature leave
    # angles pi/2 and 3pi/2 indistinguishable. A third harmonic breaks it.
    sample = d[:3].copy()
    sample['age'] = [1, 2, 2]
    sample['cross'] = [.2, .1j, .2j]
    assert cf.reflection(sample)['gcd'] == 2
    sample['age'][2] = 3
    assert cf.reflection(sample)['gcd'] == 1


def test_deliveries_and_existing_forecast():
    result = cf.run()
    fixed = json.loads((cf.HERE/'hand_clock.json').read_bytes())
    for key, level in [('held','L2'), ('calibration','L1'), ('shorter','shorter'),
                       ('no_crossing','L2')]:
        subset = 'stay' if key == 'no_crossing' else 'all'
        previous = fixed[level][subset]
        row = result[key]
        assert (row['count'], row['plus']) == (previous['n'], previous['plus'])
        contrast = row['reference_gain']
        assert contrast['zero']-contrast['nominal'] == pytest.approx(
            previous['controls']['zero']['nats'], abs=1e-7)
    assert result['L2_origins_above_1e_minus_6'] == 318
    assert sorted(result['sparse']) == ['185', '272']
    assert all(item['gcd'] == 1 for item in result['sparse'].values())
    assert result['held']['reference'] == result['calibration']['theta']
    assert result['trigger_all']['gain_lower'] > 310
    assert result['no_crossing']['outer_radians'][0][0] == 0.
    saved = json.loads((cf.HERE/'clock_fit.json').read_bytes())
    assert result['home0_example'] == saved['home0_example']
    assert result['chosen'] == saved['chosen']
    for key in ['calibration', 'held', 'shorter', 'even', 'odd', 'no_crossing']:
        np.testing.assert_allclose(result[key]['outer_radians'], saved[key]['outer_radians'])
