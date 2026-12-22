"""Spatial drift test with an arbitrary common multiplier at every write."""
import json

import numpy as np
from scipy.special import ndtr, expit
from scipy.stats import binomtest

from ..unison.round_screen import geometry, receive, law as arc
from ..unison_dwell import read as common
from ..unison_dwell.boundary import observations
from .law import HERE, BOOKINGS
from .read import exposure
from .repeat import NEW

H, S = arc.H, arc.S
POWERS = dict(constant=0., optical=1., hand2=1.5, hand3=2.)


def oriented_qr(x):
    q, r = np.linalg.qr(x, mode='reduced')
    return q*np.where(np.diag(r)<0, -1., 1.)


def redundant(G, m2):
    """Two fixed orthonormal columns killed by the transpose of (G; mI)."""
    return oriented_qr(np.vstack((np.eye(len(G), 2), -G[:2].T/np.sqrt(m2))))


def det(v, u):
    return v[0]*u[1]-v[1]*u[0]


def directions(cov, precision, pred, a, b):
    """Uses prior observations and the exogenous load record only."""
    pair = np.column_stack((a*pred, b*pred))
    q = oriented_qr(a[:, None]*(precision@pair))
    W = np.sqrt(2*S)*q/a[:, None]
    values, axes = np.linalg.eigh(W.T@cov@W)
    c = values[-1]
    L = (axes*np.sqrt(c-values))@axes.T
    v, u = W.T@pair[:, 0], H*(W.T@pair[:, 1])
    scale = np.sqrt(c*(v@v)+u@u+2*c)
    # A power heuristic. Validity only uses predictability and the bound.
    stake = np.clip(2*ndtr(det(v, u)/scale)-1, 0., .9)
    return W, L, c, stake


def compare(rate, delta, eta, cov, pred, d):
    precision = np.linalg.inv(cov)
    results = {}
    for key, exponent in POWERS.items():
        signs, stakes = [], []
        for j, row in enumerate(d):
            a = row**exponent
            b = row**1.5 if key=='optical' else row
            W, L, _, w = directions(cov, precision, pred[j], a, b)
            v = W.T@(a*rate[j])
            u = W.T@delta[j]+L@eta[j]
            sign = np.sign(det(v, u))
            if sign not in (-1, 1):
                raise ArithmeticError('unresolved orientation')
            signs.append(sign)
            stakes.append(w)
        results[key] = dict(positive=int(np.sum(np.array(signs)>0)),
                            log_e=float(np.log1p(np.multiply(stakes, signs)).sum()),
                            stake_squared=float(np.dot(stakes, stakes)))
    return results


def trial(folder):
    info, tape, _, receipts = common.receive(folder)
    if (tape['lab'].size or tape['rate'][:, :, 3].any() or
            (0 in info['final_loads'] and 2 in info['final_loads'])):
        raise ValueError('unexpected preparation')
    c = geometry.chart(info['faces'])
    G, m2 = common.matrices(c)
    drive = receive.loads(info, {k:v for k,v in tape.items() if k!='lab'})@G
    _, C, xo, xc = observations(c, G, m2, tape)
    opened = np.column_stack(((tape['lo']+tape['hi'])/2, tape['rate'][:, :, 0]))
    eta = np.sqrt(S)*(opened@redundant(G, m2))
    rate = tape['rate'][:, :, 1]
    d = expit(-np.sqrt(1+np.arange(len(rate)))[:, None]*exposure(info, c)[:, :, 0])
    edge = d[:, c.edges].mean(axis=2)
    mean = (edge[:-1]+edge[1:])/2
    pred = rate[:-1]+drive[1:]-H*((mean*(xc[:-1]@G.T))@G+m2*xc[:-1])
    cov = 2*C+S/2*np.eye(len(C))
    return dict(key=folder.name, writes=len(rate), sha256=receipts[0]['active_sha256'],
                tests=compare(rate[1:], (xc-xo)[1:], eta[1:], cov, pred, d[1:]))


def score(rows):
    n = sum(max(0, t['writes']-1) for t in rows)
    result = dict(increments=n)
    for k in POWERS:
        total = {field:sum(t['tests'][k][field] for t in rows)
                 for field in ('positive', 'log_e', 'stake_squared')}
        total['p_two_sided'] = binomtest(total['positive'], n).pvalue if n else None
        result[k] = total
    return result


def run():
    result = {}
    for key, root, bookings in [('L1','records',BOOKINGS[:4]), ('L2','records',BOOKINGS[4:]),
                                ('repeat','repeat',NEW)]:
        rows = [trial(HERE/root/f'L{l}-{s}') for l,s in bookings]
        longest = max(rows, key=lambda t:t['writes'])
        result[key] = dict(trials=rows, longest=longest['key'], all=score(rows),
                           shorter=score([t for t in rows if t is not longest]))
    return result


if __name__=='__main__':
    HERE.joinpath('direction.json').write_text(json.dumps(run(), indent=2, allow_nan=False)+'\n')
