"""Recover both quadratures from the delivered doublet reports and measured settings."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.special import ndtr

from ...chime import sphere
from ...unison_loom import aperture, reader
from ..contact_phase import shared
from ..registration import split
from ..surface_recovery import collect, common

WINDOW = 24
EVENT = [('home', int), ('other', int), ('corner', int), ('label', int), ('accept', bool),
         ('q', float), ('v', float), ('x', float), ('y', float), ('uniform', float), ('bits', int)]


def axes(grid, contrast, electric, corners):
    """Half the predicted determinant phase, without using any loop magnitude."""
    # The opening determinant is exp(-i*z). Drift adds -H*central(E).
    price = np.zeros_like(contrast)
    price[1:] = reader.H*np.cumsum(electric[:-1], axis=0)
    price += np.sqrt(reader.S)*contrast[0]
    (labels, edges, reverse), = [r for r in grid.rings if r[1].shape[1] == 6]
    np.testing.assert_array_equal(labels, corners)
    return np.exp(.5j*(price[:, edges]*np.where(reverse, -1, 1)).sum(axis=-1))


def questions(info, contrasts, mask, corners):
    """No detector value from any of the rings, auxiliary uniforms or hand signs."""
    grid = reader.layout(info)
    settings = dict(lo=contrasts, hi=-contrasts)
    solution = reader.replay(info, settings, mask, stop=len(contrasts))
    axis = axes(grid, contrasts, solution['electric'], corners)
    trace = solution['loop'][:, corners, 2:]@np.array([1., 1j])
    corrected = trace*axis
    error = float(abs(corrected.imag).max())
    if not error <= 1.e-8 or not np.all(abs(corrected) <= 2+1.e-8):
        raise ValueError(f'wrong phase calibration, error {error}')
    return 1-abs(corrected)**2/4, axis, error


def sample(info, tape, mask):
    f, a, b, slot, gate, ac, bd = aperture.schedule(info).T
    words = sphere._codes(info).reshape(len(info['partners']), -1, 3).astype(int)
    delta = (tape['lo'][:WINDOW]-tape['hi'][:WINDOW])/2
    v, axis, error = questions(info, delta, mask, f)
    batch = []
    for t, contrast in enumerate(delta):
        code = words[a, t, slot]
        charge = code//27+code//9 % 3-2
        odd = abs(charge) == 1
        accept = code//3 % 3 != 1
        np.testing.assert_array_equal(accept[odd],
                                      (charge*np.sign(b-a)*contrast[gate] > 0)[odd])
        prev = tape['close'][t-1] if t else np.zeros_like(contrast)
        one = np.where(a < b, tape['lo'][t, gate], tape['hi'][t, gate])
        q = ndtr(charge*(one-prev[gate])*np.sqrt(reader.S/(6 if t else 2)))
        noise = ((tape['lo'][t]+tape['hi'][t])/2-prev)*np.sqrt(reader.S/(2 if t else 1))
        bits = 2*(noise[ac] > 0)+(noise[bd] > 0)
        u = 2*ndtr(abs(noise[ac]))-1
        z = (tape['rate'][t, f, 2:]@np.array([1., 1j]))*axis[t]
        rows = np.empty(len(f), EVENT)
        rows['home'], rows['other'], rows['corner'], rows['label'] = a, b, f, t+1
        rows['q'], rows['accept'], rows['v'] = q, accept, v[t]
        rows['x'], rows['y'], rows['uniform'], rows['bits'] = z.real, z.imag, u, bits
        batch.append(rows[odd])
    return np.concatenate(batch), len(delta)*len(f), error


def sources(roots):
    for i, (groups, _) in enumerate(collect.PANELS):
        for name, keys in groups.items():
            yield f'{i}-{name}', roots[i]/name, keys, collect.manifests(i)[name]
    yield 'common', roots[2], common.KEYS, common.MANIFESTS
    pins = json.loads(Path(shared.__file__).with_suffix('.json').read_bytes())['manifests']
    yield 'meeting', roots[3], shared.KEYS, pins


def part(job):
    name, folder, keys, pins, out = job
    rows, counts, errors = [], [], []
    for key, info, tape, spindle, _ in split.deliveries(folder, keys=keys, manifests=pins):
        records, count, error = sample(info, tape, spindle != 0)
        rows.append(records)
        counts.append((len(records), count))
        errors.append(error)
    np.savez(out/f'{name}.npz', events=np.concatenate(rows), counts=counts, errors=errors,
             keys=keys, spindle=pins['spindle'], loom=pins['loom'])
    return name, len(rows), sum(map(len, rows)), max(errors)


def run(roots, out, workers):
    out.mkdir(exist_ok=False, parents=True)
    jobs = [(*job, out) for job in sources(roots)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for record in pool.map(part, jobs):
            print(record, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('roots', type=Path, nargs=4)
    parser.add_argument('out', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    run(args.roots, args.out, args.workers)
