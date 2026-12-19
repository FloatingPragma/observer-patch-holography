"""Test the change of centre using the same comparison at two local receivers."""
import json
import numpy as np
from scipy.linalg import block_diag
from scipy.stats import chi2

from . import two_centres as tc
from .clock import HERE

RULES = dict(offset=[0], vector=[0, 1, 2, 3], surface=[0, 4],
             chord=[0, 5], projected=[0, 6], reversed=[0, 1, 2, 3])


def design(rec):
    d = rec['design']
    n, r = d['n'], d['receivers']
    z = (n@r.T).clip(-1., 1.)
    arc = np.diff(np.arccos(z), axis=1)
    chord = np.diff(np.sqrt(2-2*z), axis=1)
    projection = n@(r[0]-r[1])
    return np.column_stack([np.ones(len(n)), n, arc, chord, projection])


def split(entries):
    a, b, c, d = entries.values()
    return [(r, r['design']['sources'] < 12) for r in (a, b)], [
        (r, r['design']['sources'] >= 12) for r in (c, d)]


def areas(panel, end):
    points, gains, actual, expected, noise = [], [], [], [], []
    for r, pick in panel:
        points.append(design(r)[pick])
        gains.append(r['x'][pick, :, end-8:end].mean())
        actual.append(np.sum(r['x'][pick, 0, :end]-r['x'][pick, 1, :end], axis=1))
        expected.append(np.sum(r['mu'][pick, 0, :end]-r['mu'][pick, 1, :end], axis=1))
        u = r['u'][pick, :, :end].reshape(pick.sum(), -1)
        noise.append(3*u@u.T)
    return dict(points=np.vstack(points), gain=float(np.mean(gains)), y=np.concatenate(actual),
                expected=np.concatenate(expected), cov=block_diag(*noise))


def fit(train, test, name):
    cols = RULES[name]
    X = train['points'][:, cols]
    Z = test['points'][:, cols].copy()
    if name == 'reversed':
        Z[:, 1:] *= -1
    B = np.linalg.solve(train['cov'], X)
    cov = np.linalg.inv(X.T@B)
    beta = cov@B.T@train['y']
    return beta, cov, Z@beta, Z@cov@Z.T


def evaluate(train, test, name):
    beta, cov, pred, extra = fit(train, test, name)
    baseline = fit(train, test, 'offset')[2]
    residual = test['y']-pred
    C = test['cov']
    q = residual@np.linalg.solve(C+extra, residual)
    w = np.linalg.solve(C, pred-baseline)
    return dict(beta=beta.tolist(), se=np.sqrt(cov.diagonal()).tolist(),
                gain=float((2*test['y']-pred-baseline)@w),
                gain_sd=float(2*np.sqrt(w@C@w)), q=float(q),
                tail=float(chi2.sf(q, len(pred))))


def weights(delta, end, blocks):
    """Later reading minus earlier one, interpolated at the proposed shift."""
    t = np.arange(end)
    top = (t[:, None]//(end//blocks) == np.arange(blocks)).T.astype(float)
    lag = t[None, :, None]-abs(delta)[:, None, None]-t[None, None, :]
    frac = np.maximum(1-abs(lag), 0)
    w = np.empty((len(delta), blocks, 2, end))
    i = np.arange(len(delta))
    late = (delta >= 0).astype(int)
    w[i, :, late] = top
    w[i, :, 1-late] = -top@frac
    return w


def repeat(r, pick, delta, end, blocks):
    w = weights(delta, end, blocks)
    column = np.einsum('ikht,ihtc->ikhtc', w, r['u'][pick, :, :end])
    H = column.reshape(len(w)*blocks, -1)
    actual = H@r['y'][:, :end].ravel()
    guide = np.einsum('ikht,iht->ik', w, r['mu'][pick, :, :end]).ravel()
    return actual, guide, 3*H@H.T


def check(test_set, shift, end=tc.T, blocks=4, floor=.01):
    rows = []
    ix = 0
    for r, pick in test_set:
        n = pick.sum()
        y, m, C = repeat(r, pick, shift[ix:ix+n], end, blocks)
        # Some early blocks repeat exactly the same meter axis. Keep a
        # well-resolved orthogonal basis before scaling to unit noise.
        eig, U = np.linalg.eigh(C)
        keep = eig > floor**2
        W = U[:, keep]/np.sqrt(eig[keep])
        z, v = y@W, m@W
        rows.append((len(z), z@z, z@v, v@v))
        ix += n
    size, q, num, norm = np.sum(rows, axis=0)
    return dict(df=int(size), q=float(q), tail=float(chi2.sf(q, size)),
                directed=float(num/np.sqrt(norm)), expected=float(np.sqrt(norm)))


def trial(entries, end=tc.T):
    train_set, test_set = split(entries)
    train, test = areas(train_set, end), areas(test_set, end)
    forecasts = {name: fit(train, test, name)[2]/train['gain'] for name in RULES}
    forecasts['zero'] = np.zeros_like(test['y'])
    return dict(end=end, ntrain=len(train['y']), ntest=len(test['y']), scale=train['gain'],
                differences={k: evaluate(train, test, k) for k in RULES},
                floors={str(f): check(test_set, forecasts['vector'], end, 4, f)
                        for f in (.001, .1)},
                shifts={k: dict(total=check(test_set, d, end, 1),
                                blocks=check(test_set, d, end, 4)) for k, d in forecasts.items()})
