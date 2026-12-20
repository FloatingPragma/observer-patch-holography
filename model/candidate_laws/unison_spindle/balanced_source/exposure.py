"""Recover the one-turn design and independently check its entire phase response."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from ...chime import sphere
from ...unison_loom import balance, reader
from .. import clock, clock_trial, overlap_clock
from ..independent_rim import reports
from ..registration import calibrate, split
from . import predict


def verify(info, words, contrast, active, selected, rows):
    """The other transaction endpoint, alternate link step and a whole-circle check."""
    grid = reader.layout(info)
    settings = {'lo': contrast/2, 'hi': -contrast/2}
    field = reader.replay(info, settings, active, stop=len(active), report=True)
    upper = words[grid.pair[:, 1], :, grid.slot[:, 1]].T
    gain = upper//27-upper//3 % 3
    swap = (gain != 0) & ((upper//27+upper//9 % 3) % 2 == 1)
    # Along (x,y) = (t,3t) the three harmonics of a one-turn hand occupy
    # bins 1, 3 and -2. Seven samples recover all of them and the constant.
    t = (2*np.pi/7)*np.arange(7)
    phase = t[:, None, None]*np.ones_like(active)
    trial = overlap_clock.propagate(grid, active, field['U'], swap, contrast, phase, 3*phase)
    a, b = rows['poly'][:, :2].T
    z = np.exp(-1j*t[:, None])
    direct = abs(a+z*b+z**3*rows['high'])**2
    coeff = np.fft.fft(direct-trial[:, selected], axis=0)/len(t)
    err = float(abs(coeff).sum(axis=0).max(initial=0.))
    # Reconstruct the central force from oriented trace channels alone.
    D = balance.design(info)[0]
    C = balance.loops(info, D)
    B = C*(6*balance.H/abs(C).sum(axis=0))
    loop = field['loop']
    force = (2*loop[:, :, 1]-3*loop[:, :, 3])/5
    impulse = gain-force@B.T
    other = np.diff(field['electric'], axis=0, prepend=np.zeros_like(gain[:1]))
    power = impulse**2@abs(D).T
    diff = float(abs(power-other**2@abs(D).T).max())
    if not max(err, diff) <= 1.e-7:
        raise ArithmeticError((err, diff))
    return power, err, diff


def sample(info, tape, spindle, loom):
    n = min(predict.WINDOW, info['passes'])
    active = spindle[:n] != 0
    np.testing.assert_array_equal(active, loom[:n] != 0)
    contrast = tape['lo'][:n]-tape['hi'][:n]
    words = sphere._codes(info).reshape(active.shape[1], -1, 3)[:, :n].astype(int)
    # Use the mask only. Preserve the full authenticated word stream.
    data = clock.design(dict(info, passes=n), contrast, active.astype(int), native=True)
    origin, _ = clock_trial.routes(info, reader.layout(info), data, active)
    selected = data['age'] == 1
    short = data[selected]
    source = origin[selected]
    time = short['write']-1
    if not np.all((time == 0) | active[time-1, source]):
        raise ValueError('missing reset at starting home')
    power, error, diff = verify(info, words, contrast, active, selected, short)
    now = power[time, source]
    previous = np.where(time == 0, 0., power[time-1, source])
    base, matrix = calibrate.design(short)
    signs = np.stack([s[:n][active][selected] > 0 for s in (spindle, loom)], axis=1)
    return dict(base=base, matrix=matrix, source=source, time=time, now=now,
                previous=previous, signs=signs), [len(data), len(short)], [error, diff]


def part(job):
    name, folder, keys, pins, out = job
    rows, counts, errors = [], [], []
    for _, *entry in split.deliveries(folder, keys=keys, manifests=pins):
        record, count, error = sample(*entry)
        rows.append(record)
        counts.append(count)
        errors.append(error)
    columns = {k: np.concatenate([r[k] for r in rows]) for k in rows[0]}
    np.savez(out/f'{name}.npz', **columns, counts=counts, errors=errors,
             keys=keys, spindle=pins['spindle'], loom=pins['loom'])
    return name, len(rows), len(columns['base']), np.max(errors, axis=0)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('roots', type=Path, nargs=4)
    parser.add_argument('out', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    args.out.mkdir(exist_ok=False, parents=True)
    jobs = [(*job, args.out) for job in reports.sources(args.roots)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for record in pool.map(part, jobs):
            print(record, flush=True)
