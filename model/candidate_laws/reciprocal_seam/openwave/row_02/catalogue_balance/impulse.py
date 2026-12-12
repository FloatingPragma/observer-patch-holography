"""Three equally spaced pulse words on the catalogue lead, keeping every line."""
from hashlib import sha256
from itertools import combinations, product
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_01.regional_moments import calibrated_turns

HERE = Path(__file__).resolve().parent
STEPS = (0, 1, 2, 3, 4, 5, -1, -2, -3, -4, -5)
MANIFEST = 'c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac'


def inputs():
    files = {}
    for name in ('route', 'listeners'):
        buf = (HERE / (name + '.json')).read_bytes()
        files[name] = sha256(buf).hexdigest()
        doc = json.loads(buf)
        assert doc['manifest'] == MANIFEST and doc['lead'] == 79044661257994
        if name == 'route':
            row, = [r for r in doc['selected'] if r['id'] == doc['lead']]
            assert (row['sharpThirds'], row['birthThirds'], row['firstOut']) == (-3, 0, 3)
            a, h, b, c = row['offsets'][:4]
            assert [a,h,b,c] == [1553752664,1553752688,1553752667,1553752665]
        else:
            writes = [doc['arms'][k]['writes'] for k in ('park', 'one', 'two')]
            assert writes == [[0,0,0],[0,3,0],[0,3,3]]
    return files, [a,b,c], np.array(writes)


def pulse(n):
    """Ten local turns per site. An unoccupied site sees the identity."""
    turns, _, charges = calibrated_turns()
    assert charges[4:6] == [0, -3] and abs(n) <= 5
    result = []
    for j in (-1, 0, 1):
        drive = -n*j
        sign = int(drive < 0)
        word = [2*4+sign, 2*7+sign] * abs(drive) + [2*4, 2*4+1] * (5-abs(drive))
        action = np.eye(2, dtype=complex)
        for k in word:
            action = turns[k] @ action
        np.testing.assert_allclose(action, np.eye(2)*np.exp(1j*n*j*np.pi/6), atol=2e-14, rtol=0)
        result.append(action[1,1])
    return np.diag(result)


def projector(ket):
    return np.outer(ket, ket.conj())


def stationary(h):
    """Three independent binary waits kill every cross-line phase without selection."""
    levels = np.linalg.eigvalsh(h)
    times = np.array([np.pi/(b-a) for a,b in combinations(levels,2)])
    assert np.isfinite(times).all() and all(times > 0)
    rho = sum(projector(expm(-1j*h*(times @ bits))[:,0])
              for bits in product((0,1), repeat=3))/8
    np.testing.assert_allclose(h @ rho, rho @ h, atol=2e-13, rtol=0)
    return times, rho


def point_fit(a, b):
    """Predict the third kinetic reading under a sharp, initially resting interpretation."""
    if not 0 < 2*a < b < 4*a:
        raise ValueError("No strictly massive point fit")
    r = (b*b-4*a*a)/(2*(4*a-b))
    cp_squared = a*(2*r+a)
    return dict(candidate=r, cp_squared=cp_squared, third=float(np.sqrt(r*r+9*cp_squared)-r))


def panel(writes, load):
    # Basis includes the corresponding route flux on each possible placement.
    x = np.arange(3.)
    edges = ((0,1), (1,2))
    basis = np.eye(3)
    odd = [projector((basis[i]-basis[j])/np.sqrt(2)) for i,j in edges]
    quad = [projector((basis[i]+1j*basis[j])/np.sqrt(2)) for i,j in edges]
    fixed = np.sum(writes**2, axis=1)/36 + load*np.array([1,2,1])
    h = np.diag(fixed)+sum(odd)
    times, rho = stationary(h)

    def read(r):
        occupancy = r.diagonal().real
        parity = np.array([np.trace(p @ r).real for p in odd])
        quarter = np.array([np.trace(p @ r).real for p in quad])
        current = sum(quarter[k]-(occupancy[i]+occupancy[j])/2 for k,(i,j) in enumerate(edges))
        energy = parity.sum()+occupancy @ fixed
        np.testing.assert_allclose(energy, np.trace(h @ r), atol=1e-13)
        np.testing.assert_allclose(current, np.trace(1j*(h @ np.diag(x)-np.diag(x) @ h) @ r), atol=1e-13)
        return dict(occupied=occupancy.tolist(), odd=parity.tolist(), plus_i=quarter.tolist(),
                    energy=float(energy), current=float(current))

    arms = {}
    for name, base in [('stationary',rho), ('sharp',projector(basis[0])),
                       ('marked',np.diag(rho.diagonal())), ('uniform',rho)]:
        readings = {}
        for n in STEPS:
            u = pulse(n)
            if name == 'uniform':
                u = np.eye(3)*u[0,0]
            row = read(u @ base @ u.conj().T)
            row['increment'] = row['energy']-readings.get('0',row)['energy']
            readings[str(n)] = row
        k = [readings[str(n)]['increment'] for n in (3,4,5)]
        contrast = k[0]+k[2]-2*k[1]
        assert (contrast < -.008) if name == 'stationary' else abs(contrast) < 1e-12
        arms[name] = dict(readings=readings, contrast=contrast)
    target = arms['stationary']['readings']
    prediction = point_fit(*(target[n]['increment'] for n in ('1', '2')))
    prediction['observed'] = target['3']['increment']
    return dict(load=load, waits=times.tolist(), arms=arms, sharp_hypothesis=prediction)


def acquire():
    files, owners, writes = inputs()
    return dict(release='20261203-electric-seams-v1', run='level202-r7904',
                manifest=MANIFEST, inputs=files, owners=owners,
                units='Replica means in unit exchange energy and one link per exchange exposure',
                preparations=[panel(writes, g) for g in (0, 8)], restEnergy=None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    opt = parser.parse_args()
    if not __debug__:
        raise SystemExit('Use assertions')
    path = HERE / 'impulse.json'
    data = json.loads(json.dumps(acquire(), allow_nan=False, default=float),
                      parse_float=lambda x: round(float(x),10))
    if opt.write:
        path.write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    assert data == json.loads(path.read_bytes())
    for p in data['preparations']:
        print('Load cost', p['load'], 'second difference', p['arms']['stationary']['contrast'])


if __name__ == '__main__':
    main()
