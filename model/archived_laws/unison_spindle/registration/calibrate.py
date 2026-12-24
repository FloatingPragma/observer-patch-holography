"""Learn two hand rotations from active signs without a frequency calibration."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from ...unison_loom import reader
from .. import clock, clock_trial as trial, trial_booking as booking
from ..paired_signals import read
from . import terminal


def design(data):
    """Plus probability is linear in z, w and z times conjugate w (real and imaginary)."""
    if np.any(data['age'] != 1) or np.any(data['poly'][:, 2:] != 0):
        raise ValueError('only one active turn allowed')
    a, b = data['poly'][:, :2].T
    c = data['high']
    offset = abs(a)**2+abs(b)**2+abs(c)**2
    terms = np.stack([a.conj()*b, a.conj()*c, c.conj()*b], axis=1)
    matrix = 2*np.stack([terms.real, -terms.imag], axis=2).reshape(len(a), 6)
    return offset, matrix


def fit(rows):
    offset, X = design(rows)
    rank = int(np.linalg.matrix_rank(X))
    if rank != 6:
        raise ValueError('unidentified phase coefficients')
    G = X.T@X
    V = np.linalg.inv(G)
    beta = np.linalg.solve(G, X.T@(rows['plus'].astype(float)-offset))
    # Each fitted coordinate is a sum of independent, bounded weighted answers.
    radius = np.sqrt(.5*np.diag(V)*np.log(12/.001))
    z = beta[::2]+1j*beta[1::2]
    error = np.hypot(radius[::2], radius[1::2])
    if not np.all(abs(z[:2]) > 0):
        raise ValueError('zero fitted phase')
    angles = (-np.angle(z))%(2*np.pi)
    spread = np.full(3, np.pi)
    use = abs(z) > error
    spread[use] = np.arcsin(error[use]/abs(z[use]))
    return dict(n=len(rows), rank=rank, condition=float(np.linalg.cond(X)),
                coefficients=beta.tolist(), radius=radius.tolist(), length=abs(z).tolist(),
                angles=angles.tolist(), half_width=spread.tolist(),
                cross_discrepancy=float(abs(z[0]*z[1].conj()-z[2])))


def records(info, tape, h):
    n = min(clock.STOP, len(h))
    mask = h[:n] != 0
    data = clock.design(info, tape['lo'][:n]-tape['hi'][:n], mask.astype(int))
    _, tags = trial.routes(info, reader.layout(info), data, mask)
    take = (~data['stay']) & (data['write'] <= terminal.WIDTH)
    return data[take], tags[take]


def fit_archive(root):
    ref = json.loads((read.HERE/'native.json').read_bytes())
    books, groups = {}, dict(spindle=[], loom=[])
    for arm in groups:
        path = root/arm/'manifest.json'
        if booking.digest(path) != ref[arm]:
            raise ValueError('unknown calibration records')
        books[arm] = json.loads(path.read_bytes())
    for key, entry in books['spindle'].items():
        if isinstance(ref['cases'][key], dict):
            continue
        control = books['loom'][key]
        for name in ('home.json', 'pass.npz'):
            if entry['files'][name] != control['files'][name]:
                raise ValueError('different matched preparations')
        info, tape, h = trial.read(root/'spindle', key, entry)
        _, _, other = trial.read(root/'loom', key, control)
        np.testing.assert_array_equal(h != 0, other != 0)
        data, tags = records(info, tape, h)
        unit = data[tags[:, 1] == 0]
        for arm, signs in [('spindle', h), ('loom', other)]:
            block = unit.copy()
            block['plus'] = signs[block['write']-1, block['receiver']] > 0
            groups[arm].append(block)
    return {arm:two_fits(np.concatenate(rows)) for arm, rows in groups.items()}


def two_fits(data):
    estimate = fit(data[data['age'] == 1])
    start = estimate['angles'][:2]
    opt = minimize(lambda v:-clock.score(data, *v), start, method='Nelder-Mead',
                   options=dict(xatol=1.e-9, fatol=1.e-7))
    if not opt.success:
        raise ArithmeticError(opt.message)
    estimate['constant'] = dict(n=len(data), angles=(opt.x % (2*np.pi)).tolist(),
                                log_improvement=float(-opt.fun-clock.score(data, *start)))
    return estimate


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    print(json.dumps(fit_archive(parser.parse_args().root), indent=2, allow_nan=False))
