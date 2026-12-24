"""An opening, a close and the adjacent rings register the distant field."""

import argparse
import json
from pathlib import Path
from statistics import NormalDist

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

from ...unison_loom import balance
from ..registration import split
from . import mirror, reflections

WIDTH = 4
SHIFTS = np.arange(-2, 3)
Z = NormalDist().inv_cdf(1-.01/(2*len(SHIFTS)))
RECEIPT = Path(__file__).with_name('offset.json')


def impulse(info):
    c = balance.loops(info, balance.design(info)[0])
    return csr_matrix(-balance.H*c*(6/abs(c).sum(axis=0)))


def windows(x):
    total = np.pad(x.cumsum(axis=0), ((1, 0), (0, 0)))
    return total[WIDTH:]-total[:-WIDTH]


def noise(w, force):
    """Push the weights back to the independent raw readings before squaring."""
    left, right = ((WIDTH, 0), (0, 0)), ((0, WIDTH), (0, 0))
    opening = np.pad(w, left)-np.pad(w, right)
    ring = windows(np.pad(w@force, ((WIDTH-1, WIDTH-1), (0, 0))))
    return (np.sum(opening**2)/balance.S,
            balance.ALPHA*np.sum(ring**2)/balance.S)


def products(tape, launch, view, force):
    """A window at p uses openings p and p+4 and the four repairs beginning at p."""
    t = launch.t
    opening = (tape['lo'][t:]+tape['hi'][t:])/2
    close = tape['close'][t-1:-1]
    drive = windows(launch.ledger[t:-1])
    rate = tape['rate'][t:-1]
    field = windows((2*rate[:, :, 1]-3*rate[:, :, 3])/5)@force.T

    def change(x):
        return x[WIDTH:]-x[:-WIDTH]-drive

    a, b = change(opening), change(close)
    rows = np.arange(-SHIFTS.min(), len(a)-SHIFTS.max())
    values = np.zeros((len(SHIFTS), len(SHIFTS)+3))
    if not len(rows):
        return 0, values
    weights = view.split(b[..., None])[1][..., 0]
    weights[:, view.distance < 7] = 0.
    # The mask commutes with the reflection. The projection is self-adjoint.
    for i, shift in enumerate(SHIFTS):
        w = weights[rows+shift]
        values[i, 0] = np.sum(w*a[rows])
        for j, offset in enumerate(SHIFTS):
            values[i, j+1] = np.sum(w*field[rows+offset])
        values[i, -2:] = noise(w, force)
    return len(rows), values


def affine_interval(slope, limit):
    """Intersect slope*x <= limit over nonnegative x, allowing infinity."""
    if np.any((slope == 0) & (limit < 0)):
        return None
    neg, pos = slope < 0, slope > 0
    lo = float(np.max(limit[neg]/slope[neg], initial=0.))
    hi = float(np.min(limit[pos]/slope[pos], initial=np.inf))
    if lo > hi:
        return None
    return [lo, hi if np.isfinite(hi) else None]


def pure(a, g, se, sl):
    """Conservative outer intervals in the magnitude for each sign of gain."""
    out = {}
    for name, sign in [('positive', 1), ('negative', -1)]:
        signed = sign*g
        interval = affine_interval(np.r_[signed-Z*sl, -signed-Z*sl],
                                   np.r_[a+Z*se, -a+Z*se])
        if interval is not None:
            out[name] = interval
    return out


def constraints(a, G, se, sl):
    """Fractions q and inverse gain u. Bound |G q - a u| by Z (sl + se u)."""
    matrix = np.vstack([np.column_stack((G, -a-Z*se)), np.column_stack((-G, a-Z*se))])
    return matrix, Z*np.tile(sl, 2)


def mixture(matrix, rhs):
    eq = np.r_[np.ones(len(SHIFTS)), 0.][None, :]

    def minimize(cost):
        result = linprog(cost, A_ub=matrix, b_ub=rhs, A_eq=eq, b_eq=[1.])
        if result.status == 2:
            raise ValueError('no nonnegative mixture')
        if result.status == 3:
            return None
        if not result.success:
            raise ArithmeticError(result.message)
        return float(result.fun)

    off = minimize(np.r_[1.*(SHIFTS == 0), 0.])
    earlier = minimize(np.r_[SHIFTS, 0.])
    later = minimize(np.r_[-SHIFTS, 0.])
    return dict(max_off=1-off, mean=[earlier, -later])


def limits(values):
    a, G = values[:, 0], values[:, 1:-2]
    se, sl = np.sqrt(values[:, -2:]).T
    if np.any(se <= 0) or np.any(sl <= 0):
        raise ValueError('missing instruments')
    unit = (a-G[:, len(SHIFTS)//2])/np.hypot(se, sl)
    intervals = {str(k):pure(a, g, se, sl) for k, g in zip(SHIFTS, G.T, strict=True)}
    return dict(unit=unit.tolist(), pure=intervals, mixture=mixture(*constraints(a, G, se, sl)))


def run(root, panel):
    total = np.zeros((len(SHIFTS), len(SHIFTS)+3))
    used = []
    for key, info, tape, _, _ in split.deliveries(
            root, keys=reflections.KEYS, manifests=panel['manifests']):
        if not used:
            available = mirror.mirrors(info)
            force = impulse(info)
            faces = info['faces']
        if info['faces'] != faces:
            raise ValueError('different detector addresses')
        launch = mirror.select(info, tape, available)
        record = panel['records'][key]
        if launch is None:
            if 'sign' in record:
                raise ValueError('different abstention')
            used.append(0)
            continue
        if (launch.t+1, launch.e) != (record['report'], record['seam']):
            raise ValueError('different launch')
        n, values = products(tape, launch, available[launch.e].electric, force)
        used.append(n)
        total += values
    return dict(manifests=panel['manifests'], intervals=used, products=total.tolist(),
                **limits(total))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--register', action='store_true')
    args = parser.parse_args()
    result = run(args.root, json.loads(reflections.RECEIPT.read_bytes()))
    if args.register:
        with RECEIPT.open('x', encoding='utf8', newline='\n') as out:
            json.dump(result, out, allow_nan=False, indent=2)
            out.write('\n')
    else:
        saved = json.loads(RECEIPT.read_bytes())
        np.testing.assert_array_equal(result['intervals'], saved['intervals'])
        np.testing.assert_allclose(result['products'], saved['products'], rtol=1.e-9, atol=1.e-8)
    print(sum(result['intervals']), result['intervals'].count(0), limits(np.array(result['products'])))
