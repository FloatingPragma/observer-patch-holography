"""Audit ancestry, score inputs, reused meters and the two external comparisons."""
import json

import numpy as np
import pytest
from scipy.special import sph_harm_y

from . import growing_view as view, early_sky as sky
from .test_thermal import compare, saved


def test_coincidences():
    # Every pair occurs twice with unrelated slot orders.
    k = np.array([[1,2,3],[1,4,5],[2,4,6],[6,5,3]])
    pairs = np.stack([k, -k], axis=2).astype(float)
    np.testing.assert_array_equal(view.overlaps(pairs), ~np.eye(4, dtype=bool))
    pairs[0,0,0] += .01
    with pytest.raises(ValueError, match='unmatched'):
        view.overlaps(pairs)
    pairs[:] = 0
    with pytest.raises(ValueError, match='ambiguous'):
        view.overlaps(pairs)


def test_recursive_imports():
    record = saved('growing_view')
    for part, folder in [('fit', view.HERE), ('check', view.HERE/'clock_replica')]:
        table = json.loads((folder/'manifest.json').read_bytes())
        for key, row in record[part].items():
            info, _, signs = view.clock_trial.read(folder, key, table[key])
            # Unfold each earlier version at its own origin. No shortest path calls.
            for h in view.RECEIVERS:
                values = row['views'][str(h)]
                known = {h}
                total = 0
                for t in range(min(info['passes'], view.spread.END)):
                    total += len(known)
                    assert values['origins'][t] == len(known)
                    assert values['entries'][t] == total
                    if t < len(values['final_signs']):
                        assert values['final_packets'][t] == len(known)
                        assert values['final_signs'][t] == np.count_nonzero(signs[:, list(known)])
                    known |= {j for i in known for j in info['neighbors'][i]}
                assert len(known) == 320


def test_one_holdout():
    key = 'L2-106093'
    record = saved('growing_view')
    folder = view.HERE/'clock_replica'
    manifest = json.loads((folder/'manifest.json').read_bytes())
    info, tape, _ = view.clock_trial.read(folder, key, manifest[key])
    v = view.spread.unit(view.carrier.spatial(view.carrier.oriented(info)[0])[0])
    events, p = view.spread.measurements(info, tape, v)
    data = record['check'][key]
    assert events == data['launches']
    obs = tape['rate'].reshape(-1, 4)
    np.testing.assert_allclose((obs[p.meter]*p.axis).sum(1), p.y)
    zeroed = p._replace(y=np.zeros_like(p.y), guide=np.zeros_like(p.guide))
    def curve(name):
        f = record['parameters'][name]
        a = view.predict(name, f, p, data['views'])
        np.testing.assert_array_equal(a, view.predict(name, f, zeroed, data['views']))
        return a
    delta = curve('origins_0')-curve('chord')
    extra = np.sum((p.y-curve('origins_0'))**2-(p.y-curve('chord'))**2)
    w = np.zeros_like(obs)
    np.add.at(w, p.meter, delta[:, None]*p.axis)
    saved_score = record['scores']['by_history'][key]['origins_0']
    assert extra == pytest.approx(saved_score['extra'])
    assert np.sqrt(12)*np.linalg.norm(w) == pytest.approx(saved_score['se'])
    # One window, one common angular band. Combine on the original quadratures.
    use = ((p.k <= 14) & (p.lag >= 24) & (p.lag < 28) & (p.chord >= .5) & (p.chord < 1))
    w.fill(0)
    np.add.at(w, p.meter[use], p.axis[use]/use.sum())
    with pytest.raises(ValueError, match='empty band'):
        view.reach({key:data}, {key:p}, .334401, {h:info['faces'][h] for h in view.RECEIVERS})
    reader = view.reach({key:data}, {key:p}, .334401, {})
    assert np.sum(w*obs) == pytest.approx(reader['shared']['response'][3][1])
    assert np.sqrt(3)*np.linalg.norm(w) == pytest.approx(reader['shared']['se'][3][1])


def test_sky():
    compare(sky.report(), saved('early_sky'))
    key = 'L2-6093'
    info, _, _ = view.clock_trial.read(view.HERE, key, saved('manifest')[key])
    vec = view.spread.unit(view.carrier.spatial(view.carrier.oriented(info)[0])[0])
    xyz = view.spread.unit(vec[info['faces']].sum(axis=1))
    theta = np.arccos(xyz[:, 2])
    phi = np.arctan2(xyz[:, 1], xyz[:, 0])
    gain = np.asarray(info['initial_loads'])-np.asarray(info['final_loads'])
    result = saved('early_sky')['histories'][key]['moved']
    for l, expected in enumerate(result, start=2):
        # Sum spherical harmonic powers directly instead of using a Legendre matrix.
        power = sum(abs(gain@sph_harm_y(l, m, theta, phi))**2 for m in range(-l, l+1))
        assert 4*np.pi*power/(2*l+1)/(320*2/7) == pytest.approx(expected)


def test_repeats_and_ruler():
    d = sky.distances()
    for weight in np.linspace(0, 1, 101):
        def delay(z):
            target = 1/(1+z)
            return 1-2*target/((1-weight)+np.sqrt((1-weight)**2+4*weight*target))
        r = delay(2.33)/delay(.51)
        assert d['first']-1.e-12 <= r <= d['repeats']+1.e-12
    v = d['empirical']
    pred = np.diff(v['z'])*(np.asarray(v['radial'])[:-1]+v['radial'][1:])/2
    np.testing.assert_allclose(np.diff(v['transverse'])-pred, v['residual'])
    assert d['contrast']/d['contrast_se'] > 8
