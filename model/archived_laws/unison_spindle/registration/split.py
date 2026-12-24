"""Look for excess phase on retained charges without fixing the two-angle ratio."""
import argparse
import json
from pathlib import Path

import numpy as np

from .. import clock_trial as trial, trial_booking as booking
from . import calibrate, fresh, predict

DEPTH = 12


def weights(d, angles):
    """Contrasts may use every disclosed setting, never an answer in the test set."""
    one = d['age'] == 1
    _, design = calibrate.design(d[one])
    if np.linalg.matrix_rank(design) != 6:
        raise ValueError('incomplete one-label design')
    left = np.zeros((6, len(d)))
    left[:, one] = np.linalg.pinv(design)
    x, y = angles
    k = d['age']
    j = np.arange(d['poly'].shape[1])
    v = np.exp(-1j*j*x)
    a, b = d['poly']@v, d['high']*np.exp(-1j*k*y)
    z = a+b
    dx = 2*(z.conj()*(d['poly']@(-1j*j*v))).real
    dy = 2*(z.conj()*(-1j*k*b)).real
    avg = np.sum(abs(d['poly'])**2, axis=1)+abs(b)**2
    directions = np.stack([abs(z)**2-avg, dx, dy, dx+dy, dx-dy])
    groups = [one, (k >= 2) & (k <= 4), (k >= 5) & (k <= 12), k > 12]
    bank = np.vstack([left, directions, *[directions*keep for keep in groups]])
    norms = np.linalg.norm(bank, axis=1)
    use = norms > 1.e-10
    if not use[:6].all():
        raise ValueError('empty one-label direction')
    return bank[use]/norms[use, None]


def coefficients(d, W):
    """Real part of sum C[j,k] exp(i j x - i k y), after weighting signs."""
    n = int(d['age'].max())+1
    out = np.zeros((len(W), n, n), complex)
    for k in np.unique(d['age']):
        use = d['age'] == k
        poly, high = d['poly'][use, :k+1], d['high'][use]
        active = W[:, use]
        out[:, 0, 0] += active@(np.sum(abs(poly)**2, axis=1)+abs(high)**2)
        out[:, :k+1, k] = active@(2*poly.conj()*high[:, None])
        for j in range(1, k+1):
            product = np.sum(poly[:, j:].conj()*poly[:, :-j], axis=1)
            out[:, j, 0] += active@(2*product)
    return out


def evaluate(coef, x, y):
    """Group common first angles before evaluating the second trigonometric sum."""
    n = coef.shape[-1]
    j = np.arange(n)
    distinct, position = np.unique(x, return_inverse=True)
    u = np.exp(1j*distinct[:, None]*j)
    v = np.exp(-1j*y[:, None]*j)

    def first(z):
        product = z@coef.transpose(1, 0, 2).reshape(n, -1)
        return product.reshape(len(z), -1, n)[position]

    def dot(left, right):
        return np.einsum('rjk,rk->jr', left, right).real

    a = first(u)
    return dot(a, v), dot(first(1j*j*u), v), dot(a, -1j*j*v)


def allowed(coef, cells, radius, limit):
    """Cover both derivatives and the second-order remainder on each closed box."""
    k = np.arange(coef.shape[-1])
    curvature = np.sum(abs(coef)*(k[:, None]+k)**2, axis=(1, 2))
    keep = []
    for start in range(0, len(cells), 512):
        angles = (1+2*cells[start:start+512])*radius
        val, dx, dy = evaluate(coef, angles[:, 0], angles[:, 1])
        tol = limit+radius*(abs(dx)+abs(dy))+.5*radius**2*curvature[:, None]
        keep.append((abs(val) <= tol+1.e-7).all(axis=0))
    return cells[np.concatenate(keep)]


def cover(d, bits, angles):
    W = weights(d, angles)
    limit = np.sqrt(.5*np.log(2*len(W)/.001))
    co = coefficients(d, W)
    co[:, 0, 0] -= W@bits.astype(float)
    forecast = predict.predict(d, angles)
    contrast = W@(forecast-bits.astype(float))
    check, _, _ = evaluate(co, np.array([angles[0]]), np.array([angles[1]]))
    np.testing.assert_allclose(contrast, check[:, 0], rtol=0., atol=1.e-8)
    witness = float(np.max(abs(contrast))/limit)
    if np.any(co[:6, 2:, :]) or np.any(co[:6, :, 2:]):
        raise ValueError('wrong age-one projection')
    cells = np.array([[0, 0]])
    children = np.array([[0, 0], [1, 0], [0, 1], [1, 1]])
    for depth in range(1, DEPTH+1):
        radius = np.pi/2**depth
        cells = (2*cells[:, None]+children).reshape(-1, 2)
        cells = allowed(co[:6, :2, :2], cells, radius, limit)
        if len(cells):
            cells = allowed(co[6:], cells, radius, limit)
        if not len(cells):
            break
    # Recenter the torus at the frozen estimate to preserve arcs crossing zero.
    intervals = None
    if len(cells):
        centres = radius*(1+2*cells)
        pos = np.angle(np.exp(1j*(centres-angles)))+angles
        intervals = np.stack([pos.min(axis=0)-radius, pos.max(axis=0)+radius], axis=1).tolist()
    return dict(n=len(bits), projections=len(W), boxes=len(cells),
                learned_fraction_of_limit=witness, angles=intervals)


def difference(first, second):
    if first is None or second is None:
        return None
    a, b = np.array(first), np.array(second)
    return (a-b[:, ::-1]).tolist()


def deliveries(root, *, keys=fresh.KEYS, manifests=None):
    """Verified active copies of the paired settlements."""
    if manifests is None:
        manifests = json.loads((predict.HERE/'predictions.json').read_bytes())['manifests']
    for arm in fresh.ARMS:
        if booking.digest(root/arm/'manifest.json') != manifests[arm]:
            raise ValueError('different matched sample')
    books = {arm:json.loads((root/arm/'manifest.json').read_bytes()) for arm in fresh.ARMS}
    fresh.check(books, keys)
    for key in keys:
        info, tape, h = trial.read(root/'spindle', key, books['spindle'][key])
        _, _, other = trial.read(root/'loom', key, books['loom'][key])
        np.testing.assert_array_equal(h != 0, other != 0)
        yield key, info, tape, h, other


def sample(root, *, keys=fresh.KEYS, manifests=None):
    """Verified paths and both answer streams in the same order."""
    groups, blocks, tags = {arm:[] for arm in fresh.ARMS}, [], []
    for _, info, tape, h, other in deliveries(root, keys=keys, manifests=manifests):
        data, path = calibrate.records(info, tape, h)
        blocks.append(data)
        tags.append(path)
        for arm, signs in zip(fresh.ARMS, (h, other), strict=True):
            groups[arm].append(signs[data['write']-1, data['receiver']] > 0)

    return (np.concatenate(blocks), np.concatenate(tags),
            {arm:np.concatenate(values) for arm, values in groups.items()})


def report(root):
    fit = json.loads((predict.HERE/'learned.json').read_bytes())
    d, tags, groups = sample(root)
    q = tags[:, 1]
    out = {}
    for arm, bits in groups.items():
        centre = fit[arm]['constant']['angles']
        unit, minus, plus = [cover(d[q == i], bits[q == i], centre) for i in (0, -1, 1)]
        out[arm] = dict(unit=unit, vacancy=minus, double=plus,
                        vacancy_minus_unit=difference(minus['angles'], unit['angles']),
                        double_minus_unit=difference(plus['angles'], unit['angles']),
                        double_minus_vacancy=difference(plus['angles'], minus['angles']))
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    print(json.dumps(report(parser.parse_args().root), indent=2, allow_nan=False))
