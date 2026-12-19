"""Measure later hand paths on the common and decisive relay panels."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import connection, reader
from ..contact_echo import individual, panel
from ..registration import split
from ..surface_recovery import common
from . import paths


def trace(info, tape, spindle, loom, stop=48, *, charge_error=False):
    """Advance the carry rule from earlier transfers and independently check each link."""
    grid = reader.layout(info)
    mesh = connection.Mesh(info)
    np.testing.assert_array_equal(grid.pair, mesh.ends)
    words = sphere._codes(info).reshape(grid.n, -1, 3).astype(int)
    i, j = grid.pair.T
    a, b = grid.slot.T
    flux = words//27-words//3 % 3
    np.testing.assert_array_equal(flux[i, :, a], -flux[j, :, b])
    contrast = tape['lo']-tape['hi']
    pulse = contrast[0]/np.sqrt(12)
    z = np.expm1(1j*pulse)[:, None, None]
    link = np.eye(5)+z*ports.P[grid.port]+z.conj()*ports.Q[grid.port]
    check = reader.pulses(ports.H[grid.port], pulse)
    field, extra = np.zeros_like(link), np.zeros_like(link)
    for t in range(1, min(stop, words.shape[1])):
        change = flux[j, t-1, b]
        link, field = mesh.step(link, field, change)
        _, grad = reader.loops_and_gradient(grid, check)
        extra += change[:, None, None]*reader.Y-reader.H*grad
        check = check@reader.drift(extra)
        error = float(abs(link-check).max())
        if not np.isfinite(error) or (error > 1.e-8 and not charge_error):
            raise ValueError(f'carry rules disagree at report {t+1}, error {error}')
        signs = np.column_stack((spindle[t], loom[t]))
        rows, n = paths.select(grid, words[:, t], contrast[t], signs, spindle[t-1] != 0, link)
        yield t, rows, n, error


def bookings(grid):
    """Name each shared appointment by its two homes, in local appointment order."""
    peer = np.full((grid.n, 3), -1)
    i, j = grid.pair.T
    a, b = grid.slot.T
    peer[i, a], peer[j, b] = j, i
    if (peer < 0).any():
        raise ValueError('incomplete agenda')
    return peer


def cases(path):
    book = json.loads(Path(individual.__file__).with_suffix('.json').read_bytes())
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != book['cases_sha256']:
        raise ValueError('different set of conclusive relays')
    return json.loads(raw)


def save(args):
    folder, keys, pins, chosen, dest = args
    count = 0
    for key, info, tape, spindle, loom in split.deliveries(folder, keys=keys, manifests=pins):
        if chosen is not None:
            if key not in chosen:
                continue
            _, events = individual.record(info, tape)
            if events != chosen[key]:
                raise ValueError('different returned answers')
        rows = list(trace(info, tape, spindle, loom))
        by_route = {tag: np.concatenate([r[tag] for _, r, _, _ in rows]) for tag in paths.ROUTES}
        np.savez(dest/f'{key}.npz', **by_route, peer=bookings(reader.layout(info)),
                 totals=[n for _, _, n, _ in rows], error=max(e for _, _, _, e in rows))
        count += 1
    return folder.name, count


def collect(shared, relay, chosen, dest, workers):
    dest.mkdir(parents=True, exist_ok=False)
    jobs = [(shared, common.KEYS, common.MANIFESTS, None, dest)]
    jobs += [(relay/name, keys, paths.manifests(1)[name], chosen, dest)
             for name, keys in panel.RELAYS.items()]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for record in pool.map(save, jobs):
            print(record, flush=True)
    if {p.stem for p in dest.glob('*.npz')} != set(common.KEYS) | set(chosen):
        raise ValueError('missing a matched settlement')


def read(folder, keys):
    by_route = {tag: [] for tag in paths.ROUTES}
    agendas, totals, errors = {}, [], []
    for key in keys:
        with np.load(folder/f'{key}.npz') as raw:
            agendas[key] = raw['peer']
            totals.append(raw['totals'])
            errors.append(float(raw['error']))
            for tag in by_route:
                by_route[tag].append(raw[tag])
    return {k: np.concatenate(v) for k, v in by_route.items()}, totals, agendas, max(errors)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('common', type=Path)
    parser.add_argument('relay', type=Path)
    parser.add_argument('cases', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    collect(args.common, args.relay, cases(args.cases), args.out, args.workers)
