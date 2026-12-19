"""Test local electrical clock rates with arbitrary fixed reference phases."""

import argparse
import json
from pathlib import Path

import numpy as np

from ..independent_rim import reports
from ..paired_signals.standalone import KERNEL
from ..registration.fresh import ARMS
from . import predict

ALLOWANCE = 1.e-6
LIMIT = np.log(16/.01)


def load(folder):
    columns = ('base', 'matrix', 'source', 'time', 'now', 'previous', 'signs')
    pieces = {k: [] for k in columns}
    metadata, sizes = {}, {}
    for name, _, keys, pins in reports.sources([Path()] * 4):
        with np.load(folder/f'{name}.npz') as raw:
            if raw['keys'].tolist() != keys or any(str(raw[k]) != pin for k, pin in pins.items()):
                raise ValueError('wrong bookings')
            count, kept = raw['counts'].sum(axis=0).tolist()
            errors = raw['errors'].max(axis=0)
            if not np.all(errors <= 1.e-7) or kept > count:
                raise ValueError('unverified response')
            metadata[name] = dict(manifests=pins, first=keys[0], last=keys[-1], starts=len(keys),
                                  total=count, kept=kept, errors=errors.tolist())
            label = name.split('-')[0]
            sizes[label] = sizes.get(label, 0)+kept
            for k in columns:
                data = raw[k]
                if len(data) != kept or not np.isfinite(data).all():
                    raise ValueError('incomplete design')
                pieces[k].append(data)
    return {k: np.concatenate(v) for k, v in pieces.items()}, metadata, sizes


def rates(power):
    """Reuse the endpoint and quadrature of the original comparison."""
    u, w = np.polynomial.legendre.leggauss(32)
    s = (1+u)/2
    factors = s*s/(24*(1+s*s))
    average = sum(wi/2*np.exp(-power*fi) for fi, wi in zip(factors, w, strict=True))
    return {'endpoint': np.exp(-power/48), 'integrated': average}


def columns(matrix, angles, rate):
    """q = base + real(Z @ [exp(-ix), exp(-iy), exp(-i(x-y))])."""
    u, v = angles
    phase = np.multiply.outer(rate, [u, v, u-v])
    return (matrix[:, ::2]-1j*matrix[:, 1::2])*np.exp(-1j*phase)


def witness(target, base, z):
    """Choose positive factors without seeing any hand answer."""
    q = base+z.real.sum(axis=1)
    if not (np.all(q >= -1.e-9) and np.all(q <= 1+1.e-9)):
        raise ArithmeticError('bad probability')
    X = np.column_stack((z.real, z.imag))
    root = 1/np.sqrt(.01+q*(1-q))
    diff = target-q
    fit = np.linalg.lstsq(root[:, None]*X, root*diff, rcond=1.e-12)[0]
    weight = (diff-X@fit)*root**2
    # Both f(0) and f(1) must remain positive.
    risk = np.maximum(weight*q, weight*(q-1)).max(initial=0.)
    weight *= .95/max(.95, risk)
    # Bound even the relaxed set of three *independent* unit discs.
    residual = weight@z
    penalty = (abs(residual)-residual.real).sum()
    penalty += ALLOWANCE*(1+abs(weight).sum())
    return q, weight, penalty


def groups(index):
    order = np.argsort(index, kind='stable')
    return np.split(order, 1+np.flatnonzero(np.diff(index[order])))


def sensitivity(weight, z, shift):
    """Linear and quadratic costs for changing the electrical gain in one group."""
    rotated = weight[:, None]*z*shift
    linear = abs(rotated.sum(axis=0)).sum()
    quadratic = (abs(rotated)*abs(shift)).sum()/2
    return linear, quadratic


def evidence(target, base, z, group, answers, shift):
    q, weights = np.empty_like(base), np.empty_like(base)
    correction = linear = quadratic = 0.
    for ids in group:
        q[ids], weights[ids], allowance = witness(target[ids], base[ids], z[ids])
        correction += allowance
        first, second = sensitivity(weights[ids], z[ids], shift[ids])
        linear += first
        quadratic += second
    plus = np.log1p(weights*(1-q))
    minus = np.log1p(-weights*q)
    score = np.where(answers, plus, minus)
    expected = target*plus+(1-target)*minus
    bound = float(score.sum()-correction)
    radius = 0
    if bound > LIMIT:
        # Round down to a whole percent. Each group can vary independently.
        radius = max(r for r in range(101) if
                     bound-LIMIT > linear*(r/100)+quadratic*(r/100)**2)
    return dict(log_bound=bound, expected=float(expected.sum()-correction),
                correction=float(correction), groups=len(group), linear=float(linear),
                quadratic=float(quadratic), excluded_percent=radius)


def compare(data):
    base, matrix = data['base'], data['matrix']
    groupings = {k: groups(data[k]) for k in ('source', 'time')}
    tests = {}
    for when in ('now', 'previous'):
        for method, rate in rates(data[when]).items():
            for j, arm in enumerate(ARMS):
                target = base+columns(matrix, predict.ANGLES[j], 1.).real.sum(axis=1)
                z = columns(matrix, predict.ANGLES[j], rate)
                u, v = predict.ANGLES[j]
                shift = np.multiply.outer(rate-1, [u, v, u-v])
                for unit, group in groupings.items():
                    label = '_'.join([arm, unit, when, method])
                    tests[label] = evidence(target, base, z, group, data['signs'][:, j], shift)
    return tests


def run(folder):
    data, metadata, sizes = load(folder)
    tests = {'pooled': compare(data)}
    start = 0
    for name, n in sizes.items():
        if name in ('0', '1'):
            tests[name] = compare({k: v[start:start+n] for k, v in data.items()})
        start += n
    return dict(kernel=KERNEL, sources=metadata, limit=float(LIMIT), tests=tests)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    result = run(args.folder)
    body = json.dumps(result, indent=2, allow_nan=False)+'\n'
    if args.out:
        args.out.write_bytes(body.encode())
    else:
        print(body, end='')
